# BioHarness 架构对照与运行边界

BioHarness 借鉴售前方案 Harness 的阶段编排、可核对执行记录、人工闸门和增量修订，将交付对象换成可复查的单细胞 RNA 分析记录。原项目对照固定在 `ac94134163fafa698ca35c9eab72b05556ff0070`。 [Presales Harness 固定提交](https://github.com/WZ2819365003/presales-harness/commit/ac94134163fafa698ca35c9eab72b05556ff0070) · [该提交的 README](https://raw.githubusercontent.com/WZ2819365003/presales-harness/ac94134163fafa698ca35c9eab72b05556ff0070/README.md)

## 从原仓库到当前实现

| 层 | Presales Harness 固定提交 | BioHarness 当前实现与取舍 |
| --- | --- | --- |
| Runtime | 根目录 `runtime.py` 启动 OpenCode 角色。生产路径由 `src/presales/pipeline/` 与 `src/presales/service/worker.py` 编排阶段，经 Redis 和 Dramatiq 分发。 | [engine.py](../backend/engine.py) 在 SQLite 事务中登记单个阶段的执行权，再在事务以外调用 [skills.py](../backend/skills.py)。RNA 计算依赖配置好的 Cell Workbench runner。FastAPI 进程内只有一个后台执行线程，适合本机试点，长任务受该服务进程生命周期约束。 |
| Probe | `src/presales/probe/` 将执行事件收集并投影到 `flowtree`。实时画布与历史回放共用投影。 | 任务对象直接持久化阶段状态、事件、当前检查点和产物摘要。[app.py](../backend/app.py) 提供 SSE，[React](../frontend/src/) 读取运行记录。可见粒度为阶段边界，适合核对开始、结束、阻断、批准与归档。 |
| Storage | `src/presales/storage/` 管理 PostgreSQL 账本、上下文、阶段状态和 S3 对象。仓库示例使用 SeaweedFS。 | [store.py](../backend/store.py) 将任务、上传登记和检查点存入 `bioharness.sqlite3`。审查规则使用 `policies.sqlite3`。输入和产物落在本机状态目录，登记 SHA-256 与大小，下载前重新核对。部署只需本机文件系统，备份需同时覆盖数据库和产物。 |
| SkillOpt | `src/skillopt/` 经独立适配器读取运行资料，归并问题并区分全局改进、项目个性与程序缺陷。通用 Skill 变更经过人工确认和回滚。 | [policy.py](../backend/policy.py) 将反馈归入有界类别，由人决定启用相应的内置审查规则。策略有独立的版本历史。规则作用于 [审查助手](../backend/review_assistant.py) 的提示与复核重点。RNA 参数变更仍从任务修订入口发起。案例归并、跨项目复发判定、候选 Skill 改动的成对评估属于后续工作。 |
| API | `src/presales/service/api.py`、鉴权和任务队列共同服务 Web 与 CLI。任务产物、计划确认和历史通过统一接口管理。 | [app.py](../backend/app.py) 提供上传、任务推进、审批、修订、版本、产物下载、SSE 与反馈。React 使用同源接口。[cli.py](../backend/cli.py) 是本机服务启动器。入口信任范围是本机用户。 |
| MCP | `src/presales/service/mcp_tools.py` 通过带令牌的 `/mcp` 读取任务，支持按指定指纹确认改稿单。 | [mcp_server.py](../backend/mcp_server.py) 采用本机 stdio，提供 `public_references`、`run_evidence`、`run_progress`。任务证据由本机 HTTP 服务读取，再按允许字段输出。人工批准和写入操作保留在 Web/API 工作流。 |

原仓库的节点树、队列和改稿结构可分别在 [运行探针](https://github.com/WZ2819365003/presales-harness/tree/ac94134163fafa698ca35c9eab72b05556ff0070/src/presales/probe)、[阶段编排](https://github.com/WZ2819365003/presales-harness/blob/ac94134163fafa698ca35c9eab72b05556ff0070/src/presales/pipeline/stages.py)、[存储层](https://github.com/WZ2819365003/presales-harness/tree/ac94134163fafa698ca35c9eab72b05556ff0070/src/presales/storage)、[SkillOpt](https://github.com/WZ2819365003/presales-harness/tree/ac94134163fafa698ca35c9eab72b05556ff0070/src/skillopt) 和 [MCP 工具](https://github.com/WZ2819365003/presales-harness/blob/ac94134163fafa698ca35c9eab72b05556ff0070/src/presales/service/mcp_tools.py) 核对。

## 科学计算与审查

```mermaid
flowchart LR
    Upload["登记单个或多个 RNA 文库"] --> Verify["核验格式与输入指纹"]
    Verify --> Plan["确定 QC 与聚类参数"]
    Plan --> Run["本地 RNA 计算"]
    Run --> Review["核对实际 QC 与注释覆盖"]
    Review --> Decision{"人工复核"}
    Decision -->|批准| Archive["归档报告与证据"]
    Decision -->|参数修订| Plan
```

计算入口为一份 10x H5 或同一文库的 MEX 三件套。H5AD 当前可作附件登记。手工提供的参数与试点预设各有出处，计划、输入内容及实际运行配置可凭回执交叉核对。PBMC 标记结果属于初步注释，双细胞、环境 RNA 与供者间稳定性仍属需补的证据。公开 PBMC3k 实测为 2,753 个输入细胞、2,680 个保留、10 个簇、396 个 Unknown。

预运行可启用方案审批，归档前需要复核实际 QC。审查助手默认产生本地摘要。显式请求外部模型时，只发送问题、允许的汇总证据、公开来源和已批准审查规则。模型返回数字和引用须通过本地校验，模型意见按当时检查点留痕。已核验的参数和人工审批驱动计算。

原项目将客户资料维护为概览、要点与原文层。BioHarness 当前在输入核验页提供有限的本地附件预览，支持文本、表头、Word 正文和 Excel 工作表名称。PDF 可登记查阅。面向模型的证据来自运行汇总和维护的公开方法目录。 [附件预览](../backend/attachments.py) · [证据选择](../backend/review_assistant.py)

## 检查点、修订与重放

- 原项目将交付版本和改稿尝试分开。修改单基于最新交付件，审批后只重写受影响章节。它另有录制模型响应的离线回放，用于复核执行与发布链路。 [原项目增量改稿](https://github.com/WZ2819365003/presales-harness/blob/ac94134163fafa698ca35c9eab72b05556ff0070/src/presales/pipeline/revision.py)
- BioHarness 的任务 ID 标识本次分析。界面版本号标识稳定状态的检查点，创建、完成阶段、审批、暂停、恢复、失败和修订均可留下记录。一次运行通常有多个检查点，最后一次归档才形成完整交付。
- QC 修订从方案阶段开始复用上游输入凭证，并重算聚类及其下游。回退以选中的检查点内容创建一条新记录。历史事件、审查意见以及之前已登记的产物仍可核对。策略版本另有自己的编号和回退入口。
- BioHarness 的“重放”指重置所选阶段及其下游，再由实际工具推进。恢复历史状态使用“回退”。计算证据应结合输入 SHA-256、参数、代码与依赖版本对照。跨环境输出的逐字节一致性需要另外验证。

## 部署选择

| 场景 | 适用做法 |
| --- | --- |
| 原项目的离线演示 | 用固定模型记录回放出版流程。完整原项目部署还可启用 Redis worker、数据库、对象存储与模型配置。 [原项目快速开始](https://github.com/WZ2819365003/presales-harness/blob/ac94134163fafa698ca35c9eab72b05556ff0070/README.md#快速开始) |
| BioHarness 本机工作台 | 用本机 CLI 启动，默认监听 `127.0.0.1:8766`。Web 端与科学计算端可以使用两个 Python 运行环境，后者由 `--rna-runner`、`--rna-python` 指定。默认状态目录可通过 `--state` 调整。CPU/RAM 和卷空间须覆盖输入、计算暂存和各版产物。 |
| 本机外部模型或 MCP 客户端 | 外部模型可参与任务规划、对话和证据审阅。stdio MCP 可由同一机器上的客户端启动，读取已运行的本机工作台。非默认端口通过 `BIOHARNESS_PORT` 指定。上传和计算仍走本机 Web/API。 |
| 内网服务、云或 PBS | 属于另行部署。先明确共享计算运行时、作业调度、持久队列、数据库与对象存储的责任，再核对账户权限、传输、审计和回收策略。原项目的云组件提供部署分层参考，BioHarness 当前实现适合本机环回使用。 |

## 待核验的边界

1. **故障恢复**。进程中断时可从已持久化检查点重放。转为远程或多 worker 执行前，需要验证待执行队列、重复投递和运行记录在服务崩溃后的恢复语义。
2. **产物核对状态**。归档时登记摘要，下载会重新校验。现有页面首次展示历史产物使用归档时状态，损坏或被替换的产物需通过重新核验识别。迁移时还需验证数据库、WAL 与文件目录的配套备份。
3. **科学适用性**。支持单文库与按共同基因对齐的联合 RNA 输入。跨物种、批次校正、参考标签转移、SCENIC+ 与复杂人工亚型有各自的输入和证据要求，适合分别接入与验收。
4. **审查知识演进**。目前人工批准的是分类对应的预置规则。可复用的 Skill 修订需要累计样本、回归集、版本差异、效果验证，以及发布前审批。
