using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.Globalization;
using System.IO;
using System.Net;
using System.Net.Sockets;
using System.Security.Cryptography;
using System.Text;
using System.Threading;
using System.Threading.Tasks;
using System.Web.Script.Serialization;
using System.Windows.Forms;
using Microsoft.Web.WebView2.Core;
using Microsoft.Web.WebView2.WinForms;

[assembly: System.Reflection.AssemblyTitle("BioHarness · 单细胞工作台")]
[assembly: System.Reflection.AssemblyProduct("BioHarness")]
[assembly: System.Reflection.AssemblyVersion("1.0.0.0")]

internal static class Program
{
    [STAThread]
    private static int Main(string[] args)
    {
        HostOptions options = null;
        try
        {
            options = HostOptions.Parse(args);
            Application.EnableVisualStyles();
            Application.SetCompatibleTextRenderingDefault(false);
            using (var window = new WorkbenchWindow(options))
            {
                Application.Run(window);
                return window.ExitCode;
            }
        }
        catch (Exception error)
        {
            if (options != null && options.SmokePath != null)
                Receipts.TryWrite(options.SmokePath, new { status = "BLOCK", detail = error.Message });
            else
                MessageBox.Show(error.Message, "BioHarness 启动失败", MessageBoxButtons.OK, MessageBoxIcon.Error);
            return 2;
        }
    }
}

internal sealed class HostOptions
{
    internal readonly string Home = AppDomain.CurrentDomain.BaseDirectory;
    internal int Port = 8768;
    internal string State = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), "BioHarnessStudio");
    internal bool ExplicitState;
    internal string SmokePath;
    internal Uri Origin { get { return new Uri("http://127.0.0.1:" + Port.ToString(CultureInfo.InvariantCulture) + "/"); } }
    internal string Python { get { return Path.Combine(Home, "runtime", "python.exe"); } }
    internal string Runner { get { return Path.Combine(Home, "analysis", "runner.py"); } }
    internal string Bio { get { return Path.Combine(Home, "bio"); } }

    internal static HostOptions Parse(string[] args)
    {
        var options = new HostOptions();
        var seen = new HashSet<string>(StringComparer.Ordinal);
        for (int i = 0; i < args.Length; ++i)
        {
            string flag = args[i];
            if (!seen.Add(flag) || i + 1 >= args.Length || args[i + 1].StartsWith("--", StringComparison.Ordinal))
                throw new ArgumentException("启动参数缺少有效值。支持 --state PATH、--port PORT、--smoke PATH。");
            string value = args[++i];
            if (flag == "--state") { options.State = Path.GetFullPath(value); options.ExplicitState = true; }
            else if (flag == "--smoke") options.SmokePath = Path.GetFullPath(value);
            else if (flag == "--port")
            {
                int port;
                if (!int.TryParse(value, NumberStyles.None, CultureInfo.InvariantCulture, out port) || port < 1024 || port > 65535)
                    throw new ArgumentException("端口需要是 1024 到 65535 之间的整数。");
                options.Port = port;
            }
            else throw new ArgumentException("未知的启动参数：" + flag);
        }
        if (!options.ExplicitState)
        {
            string configured = Path.Combine(options.Home, "BioHarness.local-state.txt");
            if (File.Exists(configured))
            {
                if (new FileInfo(configured).Length > 8192)
                    throw new ArgumentException("本机工作目录配置文件过长。");
                string value = File.ReadAllText(configured, Encoding.UTF8).Trim();
                if (value.Length < 3 || !char.IsLetter(value[0]) || value[1] != ':' || (value[2] != '\\' && value[2] != '/'))
                    throw new ArgumentException("BioHarness.local-state.txt 须包含一个绝对的本机工作目录。");
                options.State = value;
            }
        }
        string portPath = Path.Combine(options.Home, "BioHarness.local-port.txt");
        if (!seen.Contains("--port") && File.Exists(portPath))
        {
            int configuredPort;
            if (new FileInfo(portPath).Length > 32 ||
                !int.TryParse(File.ReadAllText(portPath, Encoding.UTF8).Trim(), NumberStyles.None,
                              CultureInfo.InvariantCulture, out configuredPort) ||
                configuredPort < 1024 || configuredPort > 65535)
                throw new ArgumentException("请检查 BioHarness.local-port.txt 中的本机端口。");
            options.Port = configuredPort;
        }
        options.State = Path.GetFullPath(options.State);
        return options;
    }

    internal string StateId
    {
        get
        {
            string normalized = State.TrimEnd(Path.DirectorySeparatorChar, Path.AltDirectorySeparatorChar).ToUpperInvariant();
            using (var sha = SHA256.Create())
                return BitConverter.ToString(sha.ComputeHash(Encoding.UTF8.GetBytes(normalized))).Replace("-", "").ToLowerInvariant();
        }
    }
}

internal static class Receipts
{
    private static readonly Encoding Utf8 = new UTF8Encoding(false);

    internal static void Write(string path, object data)
    {
        Directory.CreateDirectory(Path.GetDirectoryName(path));
        File.WriteAllText(path, new JavaScriptSerializer().Serialize(data) + "\n", Utf8);
    }

    internal static void TryWrite(string path, object data)
    {
        try { Write(path, data); }
        catch (IOException) { }
        catch (UnauthorizedAccessException) { }
    }

    internal static Dictionary<string, object> Parse(string json)
    {
        return new JavaScriptSerializer().Deserialize<Dictionary<string, object>>(json);
    }

    internal static string Text(Dictionary<string, object> item, string name)
    {
        object value;
        return item != null && item.TryGetValue(name, out value) ? Convert.ToString(value, CultureInfo.InvariantCulture) : "";
    }
}

internal sealed class ServiceInfo
{
    internal bool Reused;
    internal int Pid;
    internal string Version;
}

internal static class LocalService
{
    private sealed class Health
    {
        internal bool Occupied;
        internal bool IsBioHarness;
        internal string StateId = "";
        internal string Version = "";
    }

    private sealed class Lease
    {
        internal int Port;
        internal int Pid;
        internal long Started;
    }

    internal static ServiceInfo StartOrReuse(HostOptions options)
    {
        if (!File.Exists(options.Python) || !File.Exists(options.Runner) ||
            !File.Exists(Path.Combine(options.Bio, "backend", "cli.py")) ||
            !File.Exists(Path.Combine(options.Bio, "frontend", "dist", "index.html")))
            throw new FileNotFoundException("安装目录不完整。请完整解压 BioHarness 后启动。");

        Directory.CreateDirectory(options.State);
        string stateId = options.StateId;
        using (var directoryLock = new Mutex(false, "Local\\BioHarness-state-" + stateId))
        using (var portLock = new Mutex(false, "Local\\BioHarness-port-" + options.Port))
        {
            Take(directoryLock);
            try
            {
                Take(portLock);
                try { return StartLocked(options, stateId); }
                finally { portLock.ReleaseMutex(); }
            }
            finally { directoryLock.ReleaseMutex(); }
        }
    }

    private static void Take(Mutex mutex)
    {
        try
        {
            if (!mutex.WaitOne(TimeSpan.FromSeconds(50))) throw new TimeoutException("另一个 BioHarness 窗口正在启动本机服务。请稍后重试。");
        }
        catch (AbandonedMutexException) { }
    }

    private static ServiceInfo StartLocked(HostOptions options, string stateId)
    {
        string leasePath = Path.Combine(options.State, "host-service.json");
        Lease lease = ReadLease(leasePath, stateId);
        if (lease != null && lease.Port != options.Port)
        {
            Health other = Probe(lease.Port);
            if (Matches(other, stateId, options, lease))
                throw new InvalidOperationException("此工作目录已在端口 " + lease.Port + " 运行。请使用该端口重新打开工作台。");
        }

        Health existing = Probe(options.Port);
        Lease selectedLease = lease != null && lease.Port == options.Port ? lease : null;
        bool legacyDefault = !options.ExplicitState && options.SmokePath == null && options.Port == 8766 &&
                             existing.IsBioHarness && string.IsNullOrEmpty(existing.StateId);
        if ((Matches(existing, stateId, options, selectedLease) || legacyDefault) && existing.Version != "0.1.10")
            throw new InvalidOperationException("旧版服务仍在使用此工作区。请在旧任务完成后重启电脑，再打开新版。");
        if (Matches(existing, stateId, options, selectedLease) || legacyDefault)
            return new ServiceInfo { Reused = true, Pid = lease != null && lease.Port == options.Port ? lease.Pid : 0, Version = existing.Version };
        if (existing.Occupied)
            throw new InvalidOperationException("端口 " + options.Port + " 已由其他服务或工作目录占用。请选择另一个端口。");

        var start = new ProcessStartInfo
        {
            FileName = options.Python,
            Arguments = "-B -X utf8 -m backend.cli --port " + options.Port.ToString(CultureInfo.InvariantCulture),
            WorkingDirectory = options.Bio,
            UseShellExecute = false,
            CreateNoWindow = true,
            WindowStyle = ProcessWindowStyle.Hidden,
        };
        start.EnvironmentVariables["BIOHARNESS_STATE"] = options.State;
        start.EnvironmentVariables["BIOHARNESS_HOST_STATE_ID"] = stateId;
        start.EnvironmentVariables["BIOHARNESS_PYTHON"] = options.Python;
        start.EnvironmentVariables["BIOHARNESS_RNA_RUNNER"] = options.Runner;
        start.EnvironmentVariables["MPLCONFIGDIR"] = Directory.CreateDirectory(Path.Combine(options.State, "matplotlib")).FullName;
        start.EnvironmentVariables["NUMBA_CACHE_DIR"] = Directory.CreateDirectory(Path.Combine(options.State, "numba")).FullName;

        using (Process child = Process.Start(start))
        {
            if (child == null) throw new InvalidOperationException("无法启动本机分析进程。");
            lease = new Lease { Port = options.Port, Pid = child.Id, Started = child.StartTime.ToUniversalTime().Ticks };
            Receipts.Write(leasePath, new { port = lease.Port, pid = lease.Pid, started_ticks = lease.Started, state_id = stateId });
            var clock = Stopwatch.StartNew();
            while (clock.Elapsed < TimeSpan.FromSeconds(40))
            {
                if (child.HasExited)
                    throw new InvalidOperationException("本机服务启动失败，退出码 " + child.ExitCode + "。请检查安装目录。");
                Health health = Probe(options.Port);
                if (Matches(health, stateId, options, lease))
                    return new ServiceInfo { Reused = false, Pid = child.Id, Version = health.Version };
                if (health.IsBioHarness && !string.IsNullOrEmpty(health.StateId) && health.StateId != stateId)
                    throw new InvalidOperationException("端口已由另一个 BioHarness 工作目录占用。");
                Thread.Sleep(350);
            }
        }
        throw new TimeoutException("本机服务未在 40 秒内返回可识别的健康状态。请核对安装与端口。");
    }

    private static bool Matches(Health health, string stateId, HostOptions options, Lease lease)
    {
        if (!health.IsBioHarness) return false;
        if (!string.IsNullOrEmpty(health.StateId)) return string.Equals(stateId, health.StateId, StringComparison.Ordinal);
        if (lease == null || options.ExplicitState || options.SmokePath != null) return false;
        try
        {
            using (var process = Process.GetProcessById(lease.Pid))
                return !process.HasExited && process.StartTime.ToUniversalTime().Ticks == lease.Started &&
                       string.Equals(process.MainModule.FileName, options.Python, StringComparison.OrdinalIgnoreCase);
        }
        catch (ArgumentException) { return false; }
        catch (InvalidOperationException) { return false; }
        catch (System.ComponentModel.Win32Exception) { return false; }
    }

    private static Lease ReadLease(string path, string stateId)
    {
        try
        {
            if (!File.Exists(path) || new FileInfo(path).Length > 8192) return null;
            Dictionary<string, object> row = Receipts.Parse(File.ReadAllText(path, Encoding.UTF8));
            int port, pid;
            long started;
            if (Receipts.Text(row, "state_id") == stateId && int.TryParse(Receipts.Text(row, "port"), out port) &&
                port >= 1024 && port <= 65535 && int.TryParse(Receipts.Text(row, "pid"), out pid) && pid > 0 &&
                long.TryParse(Receipts.Text(row, "started_ticks"), out started))
                return new Lease { Port = port, Pid = pid, Started = started };
        }
        catch (IOException) { }
        catch (UnauthorizedAccessException) { }
        catch (ArgumentException) { }
        catch (InvalidOperationException) { }
        return null;
    }

    private static Health Probe(int port)
    {
        if (CanBindLoopback(port)) return new Health();
        string uri = "http://127.0.0.1:" + port.ToString(CultureInfo.InvariantCulture) + "/api/health";
        var request = (HttpWebRequest)WebRequest.Create(uri);
        request.Proxy = null;
        request.AllowAutoRedirect = false;
        request.Timeout = 1000;
        request.ReadWriteTimeout = 1000;
        try
        {
            using (var response = (HttpWebResponse)request.GetResponse())
            {
                if (response.StatusCode != HttpStatusCode.OK || response.ContentLength > 16384)
                    return new Health { Occupied = true };
                using (Stream stream = response.GetResponseStream())
                using (var reader = new StreamReader(stream, Encoding.UTF8))
                {
                    char[] data = new char[16385];
                    int length = reader.ReadBlock(data, 0, data.Length);
                    if (length > 16384) return new Health { Occupied = true };
                    var row = Receipts.Parse(new string(data, 0, length));
                    return new Health
                    {
                        Occupied = true,
                        IsBioHarness = Receipts.Text(row, "application") == "BioHarness" && Receipts.Text(row, "status") == "ok",
                        StateId = Receipts.Text(row, "host_state_id"),
                        Version = Receipts.Text(row, "version"),
                    };
                }
            }
        }
        catch (WebException error)
        {
            if (error.Response != null) error.Response.Dispose();
            return new Health { Occupied = !CanBindLoopback(port) };
        }
        catch (IOException) { return new Health { Occupied = true }; }
        catch (ArgumentException) { return new Health { Occupied = true }; }
        catch (InvalidOperationException) { return new Health { Occupied = true }; }
    }

    private static bool CanBindLoopback(int port)
    {
        using (var socket = new Socket(AddressFamily.InterNetwork, SocketType.Stream, ProtocolType.Tcp))
        {
            socket.ExclusiveAddressUse = true;
            try
            {
                socket.Bind(new IPEndPoint(IPAddress.Loopback, port));
                return true;
            }
            catch (SocketException) { return false; }
        }
    }
}

internal sealed class WorkbenchWindow : Form
{
    private const string RuntimeHelp = "https://developer.microsoft.com/microsoft-edge/webview2/";
    private readonly HostOptions options;
    private readonly WebView2 browser;
    private readonly Label startup;
    private readonly ToolStripStatusLabel status;
    private CoreWebView2Environment environment;
    private ServiceInfo service;
    private bool smokeDone;
    internal int ExitCode { get; private set; }

    internal WorkbenchWindow(HostOptions options)
    {
        this.options = options;
        ExitCode = options.SmokePath == null ? 0 : 2;
        Text = "BioHarness · 单细胞工作台";
        StartPosition = FormStartPosition.CenterScreen;
        Size = new Size(1360, 880);
        MinimumSize = new Size(760, 510);
        AutoScaleMode = AutoScaleMode.Dpi;
        BackColor = Color.FromArgb(247, 250, 247);
        startup = new Label { Dock = DockStyle.Fill, Text = "正在启动本地分析工作台…", TextAlign = ContentAlignment.MiddleCenter,
                              Font = new Font("Microsoft YaHei UI", 12, FontStyle.Regular), ForeColor = Color.FromArgb(24, 73, 60) };
        browser = new WebView2 { Dock = DockStyle.Fill, Visible = false, TabStop = true };
        var footer = new StatusStrip { SizingGrip = false, BackColor = Color.FromArgb(238, 246, 240) };
        status = new ToolStripStatusLabel("启动中") { Spring = true, TextAlign = ContentAlignment.MiddleLeft };
        footer.Items.Add(status);
        Controls.Add(browser);
        Controls.Add(startup);
        Controls.Add(footer);
        if (options.SmokePath != null)
        {
            ShowInTaskbar = false;
            Opacity = 0;
        }
        Shown += Open;
    }

    private async void Open(object sender, EventArgs args)
    {
        try
        {
            string runtime = CoreWebView2Environment.GetAvailableBrowserVersionString();
            if (string.IsNullOrWhiteSpace(runtime)) throw new WebView2RuntimeNotFoundException();
            service = await Task.Run(delegate { return LocalService.StartOrReuse(options); });
            if (IsDisposed || Disposing) return;
            string profile = Path.Combine(options.State, "webview2");
            environment = await CoreWebView2Environment.CreateAsync(null, profile);
            await browser.EnsureCoreWebView2Async(environment);
            if (IsDisposed || Disposing) return;
            Configure(browser, this, false);
            browser.CoreWebView2.NavigationCompleted += Loaded;
            browser.CoreWebView2.Navigate(options.Origin.AbsoluteUri);
        }
        catch (WebView2RuntimeNotFoundException)
        {
            const string detail = "此电脑缺少 Microsoft Edge WebView2 Runtime。安装 Evergreen WebView2 Runtime 后重新打开 BioHarness。";
            if (options.SmokePath != null) Fail(detail);
            else
            {
                ExitCode = 2;
                if (MessageBox.Show(this, detail + "\r\n\r\n打开微软的下载页面？", "需要 WebView2 Runtime",
                    MessageBoxButtons.YesNo, MessageBoxIcon.Information) == DialogResult.Yes)
                    OpenExternal(new Uri(RuntimeHelp));
                Close();
            }
        }
        catch (Exception error)
        {
            if (!IsDisposed && !Disposing) Fail(error.Message);
        }
    }

    private void Configure(WebView2 view, Form owner, bool secondary)
    {
        view.AllowExternalDrop = !secondary;
        CoreWebView2 core = view.CoreWebView2;
        core.Settings.IsStatusBarEnabled = false;
        core.Settings.AreDevToolsEnabled = false;
        core.Settings.AreDefaultScriptDialogsEnabled = false;
        core.NavigationStarting += delegate(object sender, CoreWebView2NavigationStartingEventArgs args)
        {
            Uri uri;
            if (Uri.TryCreate(args.Uri, UriKind.Absolute, out uri) && IsLocal(uri)) return;
            args.Cancel = true;
            if (args.IsUserInitiated && TryExternal(args.Uri, out uri)) OpenExternal(uri);
        };
        core.NewWindowRequested += OpenLink;
        core.DownloadStarting += delegate(object sender, CoreWebView2DownloadStartingEventArgs args) { SaveFile(owner, args, secondary); };
        core.PermissionRequested += delegate(object sender, CoreWebView2PermissionRequestedEventArgs args)
        {
            args.State = CoreWebView2PermissionState.Deny;
        };
    }

    private bool IsLocal(Uri uri)
    {
        return uri.Scheme == Uri.UriSchemeHttp && string.Equals(uri.Host, "127.0.0.1", StringComparison.Ordinal) &&
               uri.Port == options.Port && string.IsNullOrEmpty(uri.UserInfo);
    }

    private static bool TryExternal(string url, out Uri uri)
    {
        return Uri.TryCreate(url, UriKind.Absolute, out uri) && uri.Scheme == Uri.UriSchemeHttps &&
               string.IsNullOrEmpty(uri.UserInfo) && !string.IsNullOrEmpty(uri.Host);
    }

    private void OpenExternal(Uri uri)
    {
        try { Process.Start(new ProcessStartInfo(uri.AbsoluteUri) { UseShellExecute = true }); }
        catch (System.ComponentModel.Win32Exception) { status.Text = "未能打开系统默认浏览器。"; }
    }

    private async void OpenLink(object sender, CoreWebView2NewWindowRequestedEventArgs args)
    {
        args.Handled = true;
        Uri uri;
        if (!Uri.TryCreate(args.Uri, UriKind.Absolute, out uri)) return;
        if (!IsLocal(uri))
        {
            if (args.IsUserInitiated && TryExternal(args.Uri, out uri)) OpenExternal(uri);
            return;
        }
        if (!args.IsUserInitiated) return;
        CoreWebView2Deferral pending = args.GetDeferral();
        Form child = null;
        try
        {
            child = new Form { Text = "BioHarness · 归档产物", StartPosition = FormStartPosition.CenterParent,
                               Size = new Size(1080, 780), MinimumSize = new Size(560, 400), AutoScaleMode = AutoScaleMode.Dpi };
            var view = new WebView2 { Dock = DockStyle.Fill };
            child.Controls.Add(view);
            child.Show(this);
            await view.EnsureCoreWebView2Async(environment);
            Configure(view, child, true);
            args.NewWindow = view.CoreWebView2;
        }
        catch (Exception error)
        {
            if (child != null) child.Close();
            if (!IsDisposed) status.Text = "未能打开产物。" + error.Message;
        }
        finally { pending.Complete(); }
    }

    private void SaveFile(Form owner, CoreWebView2DownloadStartingEventArgs args, bool secondary)
    {
        args.Handled = true;
        Uri uri;
        if (!Uri.TryCreate(args.DownloadOperation.Uri, UriKind.Absolute, out uri) || !IsLocal(uri))
        {
            args.Cancel = true;
            return;
        }
        CoreWebView2Deferral pending = args.GetDeferral();
        owner.BeginInvoke(new Action(delegate
        {
            try { PickDownloadDestination(owner, args, secondary); }
            finally { pending.Complete(); }
        }));
    }

    private void PickDownloadDestination(Form owner, CoreWebView2DownloadStartingEventArgs args, bool secondary)
    {
        try
        {
            using (var picker = new SaveFileDialog())
            {
                picker.Title = "保存 BioHarness 产物";
                picker.FileName = Path.GetFileName(args.ResultFilePath);
                picker.OverwritePrompt = true;
                picker.RestoreDirectory = true;
                if (picker.ShowDialog(owner) != DialogResult.OK)
                {
                    args.Cancel = true;
                    if (secondary && !owner.IsDisposed) owner.BeginInvoke(new Action(owner.Close));
                    return;
                }
                args.ResultFilePath = picker.FileName;
            }
            var download = args.DownloadOperation;
            status.Text = "正在保存产物…";
            download.StateChanged += delegate
            {
                if (download.State == CoreWebView2DownloadState.InProgress || IsDisposed) return;
                status.Text = download.State == CoreWebView2DownloadState.Completed ? "已保存：" + Path.GetFileName(download.ResultFilePath) : "下载已中断。";
                if (secondary && !owner.IsDisposed) owner.BeginInvoke(new Action(owner.Close));
            };
        }
        catch (Exception error)
        {
            args.Cancel = true;
            if (!IsDisposed) status.Text = "未能保存产物。" + error.Message;
        }
    }

    private async void Loaded(object sender, CoreWebView2NavigationCompletedEventArgs args)
    {
        if (!args.IsSuccess)
        {
            Fail("无法打开工作台页面。" + args.WebErrorStatus);
            return;
        }
        startup.Visible = false;
        browser.Visible = true;
        status.Text = "本地分析服务已连接";
        if (options.SmokePath == null || smokeDone) return;
        smokeDone = true;
        try
        {
            for (int attempt = 0; attempt < 100; ++attempt)
            {
                string raw = await browser.CoreWebView2.ExecuteScriptAsync(
                    "JSON.stringify({title:document.title,heading:(document.querySelector('main h1')||{}).textContent||'',root:Boolean(document.querySelector('#root .shell')),connected:Boolean(document.querySelector('.connection.connected')),file_input:Boolean(document.querySelector('input[type=file]'))})");
                var serializer = new JavaScriptSerializer();
                var document = Receipts.Parse(serializer.Deserialize<string>(raw));
                if (Receipts.Text(document, "root") == "True" && Receipts.Text(document, "connected") == "True")
                {
                    Receipts.Write(options.SmokePath, new
                    {
                        status = "PASS", native_webview = true, url = options.Origin.AbsoluteUri,
                        title = Receipts.Text(document, "title"), heading = Receipts.Text(document, "heading"),
                        file_input = Receipts.Text(document, "file_input") == "True", version = service.Version,
                        webview_runtime = environment.BrowserVersionString, service_reused = service.Reused,
                        service_pid = service.Pid, host_pid = Process.GetCurrentProcess().Id,
                    });
                    ExitCode = 0;
                    Close();
                    return;
                }
                await Task.Delay(125);
            }
            Fail("WebView2 已启动，但工作台未完成页面渲染与本机服务连接。");
        }
        catch (Exception error) { Fail(error.Message); }
    }

    private void Fail(string detail)
    {
        ExitCode = 2;
        if (options.SmokePath != null) Receipts.TryWrite(options.SmokePath, new { status = "BLOCK", detail = detail });
        else MessageBox.Show(this, detail, "BioHarness 启动失败", MessageBoxButtons.OK, MessageBoxIcon.Error);
        Close();
    }
}
