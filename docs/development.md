# 在本机运行和验证源码

[返回项目首页](../README.md) · [运行架构](architecture.md) · [Windows 使用指南](Windows桌面版.md)

## 需要的环境

基础服务使用 Python 3.12，前端使用 Node.js 24 与 npm。桌面用户直接解压 Release，无需自己构建前端。开发时建议独立设置四个路径。

| 变量 | 用途 |
| --- | --- |
| `BIOHARNESS_STATE` | 本机运行数据与版本，放在仓库外。使用 start.ps1 时通过 -StateDirectory 指定 |
| `BIOHARNESS_RNA_RUNNER` | 仓库下的 analysis/runner.py |
| `BIOHARNESS_PYTHON` | 科学计算解释器，可使用桌面包 runtime/python.exe |
| `BIOHARNESS_CELLMARKER_INDEX` | 可选。桌面包 data/cellmarker 中的 Human SQLite 索引 |

[首页](../README.md) 有完整的初次启动命令。源码服务的默认地址是 http://127.0.0.1:8766 。若同机已有同端口的版本在运行，请改用另一个空闲端口以免复用旧服务。源码运行时无需把 API 密钥写入项目文件。

## 前端和接口

在仓库根目录构建并运行输入分组测试。

```powershell
Push-Location frontend
npm.cmd ci
npm.cmd run build
node --test tests/rnaInput.test.mjs
Pop-Location
```

需要热更新时，先启动后端，然后在 frontend 目录设置 `$env:HARNESS_API_ORIGIN = 'http://127.0.0.1:8766'`，再运行 `npm.cmd run dev`。

API 路由见 [app.py](../backend/app.py)。在安装了服务依赖的环境运行 `python -m backend.mcp_server` 可通过 stdio 访问只读工具。使用非默认服务端口时同步设置 `BIOHARNESS_PORT`。

## 计算与测试

[analysis/scrna_mvp](../analysis/scrna_mvp) 包含计数读取、聚类和报告代码。独立测试环境需安装服务和科学计算依赖。完整集成测试还需要科学计算解释器和对应扩展环境。单独安装 requirements.lock 只会配置服务包。

```powershell
py -3.12 -m venv .venv
$python = '.\.venv\Scripts\python.exe'
& $python -m pip install -r requirements.lock -r analysis/scrna_mvp/requirements.txt pytest
& $python -m pytest -q
```

按需安装 [科学扩展](../science-addons.lock)。端到端测试使用已设置的 `BIOHARNESS_RNA_RUNNER` 和 `BIOHARNESS_PYTHON`。如果只想核对界面到产物的路径，先按首页启动，再运行 PBMC3k 示例，核对 QC、UMAP 和归档。请勿把公开单样本拆成多个供体来报告统计推断。

## 桌面打包边界

[desktop/build.ps1](../desktop/build.ps1) 编译 C# 外壳并检查 WebView2 SDK。完整发行构建由 [build_windows_desktop.py](../deploy/build_windows_desktop.py) 组装，依赖单独准备的 CellWorkbench v0.11 app、runtime 和 data，已构建的前端、服务虚拟环境、科学扩展及 WebView2 DLL。仓库只保存源码、方法配置和公开示例。现有打包脚本面向维护者的分目录构建环境，不能仅凭 git clone 复现整个 Windows 运行时。

公开分发前请重新核对依赖许可、二进制内嵌路径和锁定版本。不得打入用户工作区、上传、模型配置或凭据。发行 ZIP 同目录提供 SHA-256 校验文件，可在下载目录运行下列命令核对。

```powershell
Get-FileHash -Algorithm SHA256 .\BioHarness_Desktop_Windows_x64_v0.1.10.zip
Get-Content .\BioHarness_Desktop_Windows_x64_v0.1.10.sha256
```

