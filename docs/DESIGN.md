# 系统架构与模块设计

## 1. 设计目标

`seq_bioflow_parser` 面向高通量基因测序生信分析场景，处理由调度网关或模型编排器以任意分块流式下发的 YAML 分节与 `@tool(...)` 作业单，输出经双端 Index 条形码交叉污染拦截、参考基因组版本锁定与幂等落盘的可执行运行清单。

系统需满足以下核心工程约束：

1. **分块边界无关**：同一 UTF-8 作业单字节流无论按单字节、随机变长分块或整包喂入，解析出的步骤帧、工具调用参数、错误隔离项与最终提交清单必须严格一致。
2. **有界流式内存**：通过基于游标前进的 `bytearray` 环形压缩缓冲，避免增量拼接导致的二次拷贝，并对单会话滞留字节实施硬上限背压保护。
3. **跨模块版本与状态传播**：参考基因组版本和已占用双端条形码持久化于 SQLite WAL 目录层；会话开启时锁定版本快照，若运行期间目录升级或回滚，未核准的陈旧会话缓冲立即失效隔离。
4. **分层提交与故障隔离**：只读质控摘要类步骤完结即早吐；高风险比对/变异检出/派发步骤经多规则污染检查后原子提交，单帧异常仅隔离当前分节，不中断同流后续合法分节。

## 2. 模块分层与有向无环依赖

```text
Layer 4 (裁决与提交):   job_commit_arbiter
                         /      |      \     \
Layer 3 (安全与隔离): contamination_shield  tainted_step_jail
                         \      |      /     /
Layer 2 (协议状态机):       bio_pipeline_fsm
                                |
Layer 1 (入口与词法): flowcell_stream_gate   indent_tag_lexer
                         |                      |
Layer 0 (基础底座):  runsheet_wal_catalog   utf8_barcode_decoder
```

所有跨模块引用均严格指向目标子包的 `contracts.py`、`service.py` 或 `__init__.py` 公开门面，依赖图无环：

- **`runsheet_wal_catalog`**：SQLite WAL 持久层，维护参考基因组版本目录（带乐观锁版本号 `revision`）、双端 Index 条形码使用台账、会话检查点、幂等任务清单与隔离档案。
- **`utf8_barcode_decoder`**：字节级增量 UTF-8 解码器，负责流首 BOM 剥离、多字节字符（中文、Emoji、组合字符）跨块续接、非法续字节恢复与原始字节/字符偏移锚点维护。
- **`flowcell_stream_gate`**：多测序批次并发会话网关，负责会话创建、目录版本快照绑定、有界读缓冲压缩、背压阈值拦截以及目录版本变更后的陈旧态判定。
- **`indent_tag_lexer`**：增量缩进与标签词法扫描器，识别 `---step:` 分节头、缩进层级、键值分隔、转义引号字符串、带千分位分隔符数值与 `@tool(...)` 参数调用。
- **`bio_pipeline_fsm`**：生信管线阶段有限状态机，装配步骤帧、验证阶段转换拓扑（`header -> qc -> trim/align -> variant_call -> annotation -> dispatch`）、限制嵌套深度并在帧畸形或截断时执行同步恢复。
- **`contamination_shield`**：双端条形码与污染防护引擎，计算同泳道与跨批次 i7/i5 Index 汉明距离、校验样本污染率/嵌合率/Q30 阈值及参考基因组与工具白名单，并对多规则冲突执行固定优先级裁决。
- **`tainted_step_jail`**：异常与污染分节隔离区，记录截断尾帧、非法跳转、超深嵌套、未闭合标签和污染样本详情并维护续流跳过的字节计数。
- **`job_commit_arbiter`**：早吐与缓冲核准裁决器，对只读质控分节即时派发，对高风险执行分节实施版本锁核验、污染屏蔽复核及幂等事务落盘。

## 3. 状态与版本传播路径

1. `runsheet_wal_catalog` 初始化或发布参考基因组版本（如 `GRCh38.p14`、`revision=1`）并登记历史批次已用 i7/i5 条形码。
2. `flowcell_stream_gate` 为新测序会话绑定当前活跃版本与 `revision`，同时初始化有界字节缓冲区与偏移锚点。
3. 字节分块依次流经 `utf8_barcode_decoder -> indent_tag_lexer -> bio_pipeline_fsm`，产出完整 `PipelineStepFrame` 或故障帧。
4. `job_commit_arbiter` 对只读分节即时输出 `EarlyEmitEvent`；对高风险分节调用 `contamination_shield` 联合检测当前会话内与 WAL 持久台账的条形码碰撞、污染率与版本一致性。
5. 若会话期间外部触发参考库升级或回滚，`runsheet_wal_catalog` 推进最新修订号并记录历史指针；`flowcell_stream_gate` 与 `job_commit_arbiter` 在校验阶段识别陈旧会话，将未提交缓冲全部转入 `tainted_step_jail` 并拒绝落盘。
6. 校验通过的步骤按 `(runsheet_id, step_seq, payload_digest)` 幂等键原子写入 SQLite WAL 任务表与条形码锁定表。
