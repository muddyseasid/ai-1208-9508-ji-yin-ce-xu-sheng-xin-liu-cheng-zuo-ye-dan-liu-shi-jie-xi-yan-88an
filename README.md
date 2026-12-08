> 本地环境准备见 [RUNNING.md](RUNNING.md)。当前执行环境不提供 Docker，不要先尝试 `docker compose`。

# seq_bioflow_parser

高通量基因测序生信流程作业单流式解析与样本污染早拦引擎。将流式到达的 YAML 分节与 `@tool(...)` 标签作业单解析为经双端 Index 条形码交叉污染早拦与参考基因组版本锁定的可执行运行清单。

## 核心特性

- **任意切分增量解析**：面向 `---step:` 分节、缩进键值与 `@tool(...)` 调用的增量状态机，逐字节、随机分块与整包输入产出完全一致的解析事件与字符偏移。
- **有界内存与流式隔离**：按测序 Flowcell 会话维护独立有界字节缓冲区与读取游标，支持背压限流与多会话隔离。
- **双端条形码污染早拦与版本锁定**：校验 i7/i5 Index 汉明距离碰撞、样本交叉污染率、嵌合比例与参考基因组版本绑定；参考库版本升级或回滚时自动隔离未提交陈旧会话。
- **分层早吐与原子核准**：只读质控摘要步骤在分节完结后立即早吐；高风险比对、变异检出与上机派发步骤缓冲核准后经 SQLite WAL 事务原子落盘，支持幂等重试去重。
- **零第三方依赖**：仅依赖 Python 3.11 标准库，原生兼容 `linux/arm64` 与 `linux/amd64`。

## 快速运行

### 运行单元测试

```bash
PYTHONPATH=src python3 -m unittest discover -s tests -p "test_*.py" -v
```

### CLI 子命令

```bash
# 运行典型测序批次作业单解析与污染早拦演示
PYTHONPATH=src python3 -m seq_bioflow_parser.cli demo

# 运行吞吐、P95 时延与峰值内存基准
PYTHONPATH=src python3 -m seq_bioflow_parser.cli bench --items 600

# 运行随机切分等价、畸形字节与截断重放对抗验证
PYTHONPATH=src python3 -m seq_bioflow_parser.cli fuzz --seed 42 --iterations 40

# 启动内置 HTTP API 服务
PYTHONPATH=src python3 -m seq_bioflow_parser.cli serve --host 0.0.0.0 --port 8000
```

### 容器化运行

```bash
docker compose up -d --build
curl http://127.0.0.1:18337/healthz
curl http://127.0.0.1:18337/routes
docker compose down --remove-orphans
```

## 目录说明

- `src/seq_bioflow_parser/flowcell_stream_gate/`：测序批次作业单流接入、会话隔离与有界内存护栏
- `src/seq_bioflow_parser/utf8_barcode_decoder/`：跨块 UTF-8 样本注释、BOM 与非法字节恢复解码
- `src/seq_bioflow_parser/indent_tag_lexer/`：缩进层级、键值与 `@tool(...)` 标签增量词法扫描器
- `src/seq_bioflow_parser/bio_pipeline_fsm/`：生信阶段状态机、嵌套深度保护与非法跳转拦截
- `src/seq_bioflow_parser/contamination_shield/`：双端 Index 条形码端方向（相等/反向互补）碰撞、样本污染率与参考基因组版本校验，含 O(1) 按泳道端索引
- `src/seq_bioflow_parser/batch_admission_scheduler/`：并发批次准入裁决，按冲突风险与等待代价裁定只报齐一端的先到批次与排队批次的放行顺序，封单隔离缺端样本
- `src/seq_bioflow_parser/job_commit_arbiter/`：质控摘要早吐与高风险步骤核准原子提交裁决
- `src/seq_bioflow_parser/tainted_step_jail/`：污染样本、残缺缩进块与非法参数的隔离续流
- `src/seq_bioflow_parser/runsheet_wal_catalog/`：SQLite WAL 检查点、参考库版本与幂等任务表
- `docs/DESIGN.md`：架构设计与模块依赖关系
- `docs/SPEC.md`：流式作业单协议语法、状态机契约与 HTTP/CLI 接口规范
