# BioHarness 0.1.10 Windows 桌面版

[多样本差异、连续任务与注释证据](供体差异与连续计划.md)

1. 将 Windows x64 ZIP 完整解压到一个本地文件夹。
2. 双击 `BioHarness.exe`。应用会打开独立的 Windows 窗口，并启动或连接本机 BioHarness 服务。
3. 从左栏选择已有任务，或拖入 10x 文件和文件夹创建分析。在右侧查看阶段、证据、产物和版本。

## 多个样本放在同一份任务

在「新建任务」选总文件夹。确认每个 10x 文库各自占一行，再检查预估保留率和参数，联合计算后查看「逐样本质控」。详见[联合聚类](联合聚类.md)。

需要探索一个细胞群时，可以在对话中输入“请规划对上皮细胞重聚类、做拟时序，再检查全体细胞互作”。拟时序可单选，核实根细胞后执行，操作见[单群拟时序](单群拟时序.md)和[任务规划](任务规划.md)。

## 重聚类后的亚簇

在任务卡或「选群分析」进入对应母群的重聚类记录，选择同一版的亚簇 A、B，可以直接比较差异和功能。也可以对话输入“对 T 细胞的亚簇 0 和 1 做功能富集”。详见[亚簇分析](亚簇分析.md)。

## 从任务继续分析

- 在已完成的公开 PBMC3k 任务中输入“用 LIANA+ 分析所有细胞类型互作网络，999 次置换，FDR 0.05”。点击「核对选群与阈值」，先核实纳入群、物种和样本，再运行。见 [互作网络](互作网络.md) 和 [通讯统计](通讯统计.md)。
- 在选群分析中打开「多样本比较」。准备每个独立样本的同口径网络，用匿名编号标明供体。见 [多样本比较](多样本比较.md)。
- 左栏「方法与文献」可导入文本型 PDF、Markdown 或 TXT。任务中输入“查本地论文 pseudobulk”，点「打开论文片段」核对页码和出处。见 [方法库](方法库.md)。
- 左栏「多组学分析」可导入同细胞配对矩阵、组织坐标或蛋白表。核对预检结果、方法及参数后运行。关闭该面板前请下载结果。见 [多组学分析](多组学分析.md)。

## 环境与数据

LIANA+ 与 Muon 随包提供。CellChat、Seurat、MSstats 使用本机 R。totalVI、Squidpy 需要扩展 Python。跨电脑使用前请查阅多组学分析及通讯统计的环境说明，安装对应工具。没有配置的引擎会提示原因。

桌面版包含 Python、BioHarness 服务、React 界面和单样本及多样本联合 RNA 计算环境。可点「运行公开示例」体验完整流程。桌面窗口使用 Microsoft Edge WebView2 Evergreen 运行界面，Windows 11 通常自带该组件。缺少时可从 Microsoft 安装。 [WebView2 Runtime 下载](https://developer.microsoft.com/microsoft-edge/webview2/#download-section) · [Microsoft 桌面应用部署说明](https://learn.microsoft.com/microsoft-edge/webview2/concepts/distribution)

本版默认服务端口为 8768，同机并行安装可通过 BioHarness.local-port.txt 和 BioHarness.local-state.txt 分别指定独立端口和工作区。不同工作区的记录独立保存。默认使用当前 Windows 用户的 BioHarnessStudio 工作目录。若安装目录有 BioHarness.local-state.txt，则使用其中配置的本机目录。不同设备上的数据不会自动同步。窗口关闭时，本机服务可继续处理已提交的任务。在设置中可以选择仅当前窗口使用模型，或用 Windows 当前用户的凭据保护功能保存官方 DeepSeek 密钥。可以在设置中移除。便携包不附带个人密钥。

桌面壳源码、后台和技能随包提供。Cell Workbench v0.11 仍可用于多文库整合、精细注释及网络分析。解压时请保留 `runtime`、`bio`、`analysis` 和 WebView2 DLL 所在目录结构。
