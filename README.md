# BioHarness · 看得见每一步的单细胞分析工作台

把一个或多个 10x 样本拖进 Windows 工作台，写下研究问题。BioHarness 把问题拆成可检查的任务，在本机运行分析，保留每一步的阈值、图表、证据和修订历史。

**[下载 Windows x64 桌面版](https://github.com/2001zzl321/BioHarness/releases/latest)** · [首次使用](docs/Windows桌面版.md) · [任务规划](docs/任务规划.md) · [方法与架构](docs/architecture.md) · [English](#english)

![BioHarness 在公开 PBMC3k 示例中规划 T 细胞重聚类、差异表达和功能富集。右侧展示阶段与 UMAP。](docs/desktop-plan.png)

> 图中使用公开 PBMC3k 数据。用于演示供体分组的样本为模拟分组，不能用于推断真实供体间的差异。项目面向科研与方法验证。

## 用一个问题试运行

1. 从 [Releases](https://github.com/2001zzl321/BioHarness/releases) 下载 `BioHarness_Desktop_Windows_x64_v0.1.10.zip`，完整解压后双击 `BioHarness.exe`。保留同级文件夹。需要 Windows x64 和 [WebView2 Runtime](https://developer.microsoft.com/microsoft-edge/webview2/)。
2. 在左侧点 **运行公开示例**。基础 RNA 流程可在本机执行，无需模型密钥。右侧可逐步查看输入校验、分析计划、RNA 分析、结果复核和归档。
3. 核对保留细胞数、UMAP、标记基因和待定标签。完成 RNA 任务后，在对话框输入下面的请求。

> 请对 T 细胞重新聚类，分辨率 0.55。接着比较本次亚簇 0 与 1 的差异表达，做 Reactome 功能富集，FDR 设为 0.05。

4. 展开计划修改选群或阈值，确认后顺序运行。若当前版本缺少目标亚簇、供体设计有歧义或需要人工批准，队列会停在对应步骤。先看原因，再决定是否继续。

## 带入自己的数据

一个目录可以放多个样本。支持 10x Gene Expression H5 或完整 MEX 三件套。下面是同一项目中两种输入的示例。

```text
study/
├── sample_A/
│   ├── barcodes.tsv.gz
│   ├── features.tsv.gz
│   └── matrix.mtx.gz
└── sample_B/
    └── filtered_feature_bc_matrix.h5
```

每个文库只保留一份计数。预检时核对每行文件属于哪个样本。联合 RNA 分析按样本质控，按共同基因 ID 对齐，保留样本和条码映射。当前联合流程没有自动批次校正。

| 研究问题 | 从哪里进入 | 判断结果时看什么 |
| --- | --- | --- |
| 哪个样本在质控后损失最大？ | [联合聚类与逐样本质控](docs/联合聚类.md) | 按样本比较预检估算与实际保留率，检查过滤原因 |
| 为什么两个注释候选冲突？ | [精细注释 → 批量复核 → 为什么](docs/供体差异与连续计划.md) | 标记检出率差、文献来源、缺测标记和样本偏倚。证据不足可保留 Unknown |
| 目标群里还有哪些亚群？ | [重聚类与亚簇](docs/亚簇分析.md) | 在同一父群和同一重聚类版本下比较 |
| 单个细胞群能否探索连续状态？ | [单群拟时序](docs/单群拟时序.md) | 核实起点、连通性及轨迹方向的生物学依据 |
| 全部细胞类型和亚簇如何通讯？ | [互作网络](docs/互作网络.md) · [通讯统计](docs/通讯统计.md) | 配体与受体表达、置换设置及独立重复。候选互作仍需验证 |
| 两个条件下同一细胞类型有哪些差异？ | [多供体差异与富集](docs/供体差异与连续计划.md) | 核对供体、配对、计数汇总、检验背景和校正后的显著性 |
| 怎样查参数出处或核对论文？ | [方法与文献](docs/方法库.md) | 查看来源卡、页码与本地文献片段 |

### 多样本统计

![多样本差异表达的模拟分组设计，展示供体映射、样本条件、统计引擎和阈值](docs/desktop-demo.png)

同一人的多个文库需核实取样关系。可选择单群跨条件比较或双群供体内配对。GEO 匹配仅在已有完整缓存、样本可唯一对应时提供供体编号建议，分组由研究者确认。最低细胞数、CPM、FDR 和效应量均可调整。默认门槛用于探索，不能替代功效评估和混杂因素检查。

### 通讯与多组学

![全体细胞群的通讯网络与候选互作证据](docs/atlas-network.png)

桌面包包含 LIANA+ 和 Muon。voom + limma、CellChat、Seurat 和 MSstats 需要本机 R 及对应包。totalVI、Squidpy 使用扩展 Python 环境。参阅 [多样本通讯](docs/多样本比较.md)、[多组学预检](docs/多组学预检.md) 和 [多组学分析](docs/多组学分析.md)。

## 从问题到结果

```mermaid
flowchart LR
    A["文件与研究问题"] --> B["输入预检和分析计划"]
    B --> C{"参数与设计已核对？"}
    C -->|调整| B
    C -->|确认| D["本地 Python 或 R 工具"]
    D --> E["质控指标、图表与来源"]
    E --> F{"人工复核"}
    F -->|修订并保留版本| B
    F -->|通过| G["归档与后续分析"]
```

| 组件 | 可查看的实现 |
| --- | --- |
| 本机界面 | [React 工作区](frontend/src) · [Windows 桌面壳](desktop) |
| 任务和工具 | [规划](backend/task_plan.py) · [连续执行](backend/plan_queue.py) · [RNA 脚本](analysis) · [技能说明](skills) |
| 证据与版本 | [本地存储](backend/store.py) · [注释复核](backend/annotation_service.py) · [供体统计](backend/pseudobulk.py) |
| 参考与外部接口 | [文献检索](backend/paper_index.py) · [方法卡](config/methods) · [只读 MCP](backend/mcp_server.py) |

**数据边界**　默认服务监听本机环回地址。模型为可选项。启用外部模型时，问题、所选汇总或参考证据可能发往你配置的服务，请先核对发送范围。请勿在问题、截图或 Issue 中贴入 API 密钥、可识别个人的信息或未获许可的数据。仓库和便携包不附带个人凭据。

## 从源码运行

推荐先下载桌面包，复用经配套测试的科学计算环境与 CellMarker 索引。下列命令在仓库根目录的 PowerShell 执行，需要 Python 3.12、Node.js 24 和 npm。将路径改为包含 `BioHarness.exe` 的解压目录。

```powershell
$desktop = 'C:\Apps\BioHarness'
$env:BIOHARNESS_RNA_RUNNER = (Resolve-Path '.\analysis\runner.py').Path
$env:BIOHARNESS_PYTHON = (Resolve-Path "$desktop\runtime\python.exe").Path
$env:BIOHARNESS_CELLMARKER_INDEX = (Resolve-Path "$desktop\data\cellmarker\cellmarker3_human_v1.sqlite3").Path
Push-Location frontend
npm.cmd ci
npm.cmd run build
Pop-Location
.\deploy\start.ps1 -Port 8766
```

首次启动会按 [requirements.lock](requirements.lock) 建立服务环境。打开 [本机工作台](http://127.0.0.1:8766) 或 [API 文档](http://127.0.0.1:8766/docs)。桌面版和源码服务默认使用独立工作目录。完整桌面打包需要预先准备计算环境、索引、原生外壳与依赖，详见 [开发说明](docs/development.md)。

## 来源与许可

项目代码采用 [Apache-2.0](LICENSE)。架构设计参考 [presales-harness](https://github.com/WZ2819365003/presales-harness)，具体映射见 [架构对照](docs/architecture.md)。公开样例源自 [PBMC3k GRCh38](https://zenodo.org/records/14884845)，已转换为压缩 MEX。桌面版使用 [CellMarker 3.0 Human](https://zenodo.org/records/22808257) 本地索引。第三方资源分别遵循其许可，见 [NOTICE](NOTICE)、[数据来源](config/cell_tools/provenance.json) 和 [依赖许可](THIRD_PARTY_NOTICES.txt)。

## English

BioHarness is a Windows workbench for local single-cell RNA analysis. Import 10x counts, review a proposed plan, run local tools, and inspect QC, markers, figures and versioned results. Optional model assistance helps plan tasks and review aggregated evidence. Start with the public PBMC3k example in the [Windows release](https://github.com/2001zzl321/BioHarness/releases). The user interface and guides are currently in Chinese.
