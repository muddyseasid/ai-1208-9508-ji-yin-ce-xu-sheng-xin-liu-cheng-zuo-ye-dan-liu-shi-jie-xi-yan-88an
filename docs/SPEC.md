# 协议、状态机与接口规范

## 1. 流式作业单协议语法

作业单为 UTF-8 编码文本流（允许流首携带可选 UTF-8 BOM `\xef\xbb\xbf`），行尾兼容 `\n` 与 `\r\n`。每个步骤以顶格分节标记 `---step: <step_name>` 开始，内部支持缩进键值映射、列表项与工具调用标签：

```yaml
---step: runsheet_header
stage: header
run_id: FC-2026-01
ref_genome: GRCh38.p14
operator: "林博士🧬"
read_budget: 45_000_000

---step: qc_lane1
stage: qc
lane: 1
sample_id: SMP-101
phred_q30: 94.5
contamination_rate: 0.003
reads_counted: 12,500,000
@fastqc_summary(lane=1, sample="SMP-101", q30=94.5)

---step: align_lane1
stage: align
lane: 1
sample_id: SMP-101
i7_index: ATCGTTCG
i5_index: GCTAAGTC
ref_genome: GRCh38.p14
contamination_rate: 0.003
chimerism_pct: 1.1
phred_q30: 94.5
params:
  threads: 16
  mark_duplicates: true
  regions:
    - chr1
    - chr17
@bwa_mem(ref="GRCh38.p14", sample="SMP-101", threads=16)
```

### 1.1 词法规则

- **分节头**：行首（缩进 0）匹配 `---step:`，后接非空步骤名称。
- **缩进块**：仅允许空格缩进（每级 2 空格的倍数），最大嵌套深度默认 `8`；超深缩进触发帧错误并进入重同步。
- **字符串与转义**：支持双引号与单引号字面量，双引号内支持 `\"`、`\\`、`\n`、`\r`、`\t` 与 `\uXXXX` Unicode 转义。
- **数值字面量**：支持整数、浮点数、科学计数法，以及使用 `_` 或 `,` 作为千分位分组符的整数（如 `45_000_000`、`12,500,000`）。
- **工具调用标签**：以 `@<tool_name>(key=value, ...)` 表示，支持跨块参数拼接；圆括号或引号未闭合会在遇到下一分节头或 EOF 时触发隔离。
- **注释**：非引号内的 `#` 至行尾内容忽略。

## 2. 生信阶段状态机与合法转换

有效阶段集合：`header`, `qc`, `trim`, `align`, `variant_call`, `annotation`, `dispatch`。

合法转移表：
- 初始态 -> `header`, `qc`
- `header` -> `header`, `qc`, `trim`, `align`
- `qc` -> `qc`, `trim`, `align`（禁止跳过 `align` 直接进入 `variant_call` 或 `dispatch`）
- `trim` -> `trim`, `qc`, `align`
- `align` -> `align`, `qc`, `trim`, `variant_call`, `dispatch`
- `variant_call` -> `variant_call`, `qc`, `align`, `annotation`, `dispatch`
- `annotation` -> `annotation`, `qc`, `align`, `variant_call`, `dispatch`
- `dispatch` -> `dispatch`, `qc`, `header`

当步骤出现非法阶段跳转、缺失必填 `stage` 字段、嵌套超限、未闭合标签或 EOF 截断时，当前步骤封装为故障事件转入隔离区，状态机保持上一有效阶段并重同步至下一 `---step:`。

## 3. 污染拦截与早吐裁决规则

### 3.1 规则优先级（高 -> 低）

1. `VERSION_MISMATCH`：会话绑定参考库已过期，或步骤声明的 `ref_genome` 与当前活跃版本不匹配。
2. `BARCODE_COLLISION`：同泳道两个不同样本，任一端 Index（`i7_index` / `i5_index`）与对方任一端相等或互为反向互补（含 i7/i5 交叉相等）即禁止同时准入；同泳道历史台账已占条形码的最小汉明距离低于阈值（默认 `min_hamming_distance = 2`）同样拦截。
3. `BARCODE_END_MISSING`：封单时双端 Index 执行样本（`align`/`variant_call`）缺少任一端条码，整样本进隔离。
4. `CONTAMINATION_EXCEEDED`：`contamination_rate > max_contamination_rate`（默认 `0.02`）、`chimerism_pct > max_chimerism_pct`（默认 `5.0`），或阴性对照样本 `NTC` 读段泄漏超标。
5. `TOOL_POLICY_VIOLATION`：调用了未在当前参考库白名单注册的工具或参数非法。
6. `PHRED_Q30_LOW`：高风险步骤测序质量 `phred_q30 < min_phred_q30`（默认 `85.0`）。

#### 3.1.1 端方向准入规则与并发批次裁决

- **端方向冲突（同泳道互斥）**：对同泳道不同样本 A、B，若 `i7_A`、`i5_A` 中任一端等于 `i7_B`、`i5_B` 中任一端或其反向互补，则二者不得同时准入。该判定由按泳道分区的 O(1) 精确端索引 `LaneBarcodeIndex` 承担，索引同时保存原始端并在探测时计算反向互补。
- **封单缺端隔离**：流式到达的批次可能先报齐一端、另一端尚未到达；缺端样本在封单（seal）前保持等待，封单时仍缺任一端即以 `BARCODE_END_MISSING` 进隔离。
- **并发批次排产裁决**：`BatchAdmissionScheduler` 对等待中的样本按“冲突风险 + 等待代价”打分。存在具体条形码冲突的请求无论等待多久一律隔离；无冲突的缺端请求等待缺失端到达；完整且无冲突的请求按释放分数（等待时长、队列前方数量、被级联阻塞的后代数）公平放行。

### 3.2 分层提交策略

- **即时早吐（`readonly`）**：`stage` 为 `header` 或 `qc`，且所有调用工具均属只读报告工具（如 `fastqc_summary`、`lane_telemetry`），帧完结即产出早吐事件。
- **缓冲核准（`execution`）**：`trim`、`align`、`variant_call`、`annotation`、`dispatch` 或含写执行工具的步骤先入会话待决队列，在会话结束核验或显式提交前经污染屏蔽与目录版本复核，通过后通过 SQLite WAL 事务原子写入可执行清单并锁定条形码。

## 4. CLI 与 HTTP API 契约

### 4.1 CLI 子命令

- `python3 -m seq_bioflow_parser.cli demo [--data-dir PATH]`
- `python3 -m seq_bioflow_parser.cli bench [--items 600] [--data-dir PATH]`
- `python3 -m seq_bioflow_parser.cli fuzz [--seed 42] [--iterations 40] [--data-dir PATH]`
- `python3 -m seq_bioflow_parser.cli serve [--host 0.0.0.0] [--port 8000] [--data-dir PATH]`

`--data-dir` 默认读取环境变量 `DATA_DIR`，未设置时落到系统临时目录下的 `seq_bioflow_parser` 子目录，绝不写入源码树。

### 4.2 HTTP 端点

- `GET /healthz`：健康检查与当前活跃目录版本摘要。
- `GET /routes`：已注册 HTTP 路由清单。
- `GET /api/v1/catalog/version`：查询当前参考基因组版本、修订号与版本历史。
- `POST /api/v1/catalog/version`：发布新参考基因组版本（校验乐观锁 `expected_revision`）。
- `POST /api/v1/catalog/rollback`：回滚到历史修订版本并隔离陈旧活跃会话。
- `POST /api/v1/sessions`：创建流式测序作业单会话并绑定当前目录版本。
- `POST /api/v1/sessions/<session_id>/feed`：向指定会话增量喂入 UTF-8 文本或 Base64 字节分块。
- `POST /api/v1/sessions/<session_id>/finish`：通知流结束，触发缓冲核准与原子提交。
- `GET /api/v1/runsheets`：查询已核准落盘的可执行运行清单。
- `GET /api/v1/quarantine`：查询被隔离的异常或污染步骤记录。
- `POST /api/v1/admission/batch`：登记并发批次样本准入主张（可只报一端），按冲突风险与等待代价裁决放行/等待/隔离。
- `POST /api/v1/admission/seal`：封单，释放完整无冲突的等待请求，并将仍缺任一端条码的样本隔离。
