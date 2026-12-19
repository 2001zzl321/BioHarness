"""Text-only OpenAI-compatible chat and a disclosure-limited analysis summary."""

from dataclasses import dataclass, field
from http.client import HTTPConnection, HTTPSConnection, HTTPException
from ipaddress import ip_address
import json
import re
from time import monotonic
from urllib.parse import urlsplit


DEFAULT_BASE_URL = "https://api.deepseek.com"
DEFAULT_MODEL = "deepseek-flash"
REQUEST_TIMEOUT = 45.0
MAX_MESSAGES = 24
MAX_MESSAGE_BYTES = 12_000
MAX_CONVERSATION_BYTES = 48_000
MAX_RESPONSE_BYTES = 1_048_576
MAX_REPLY_BYTES = 32_000
MAX_REPLY_TOKENS = 4096

_STATUSES = ("PASS", "WARN", "BLOCK")
_MODALITIES = {
    "RNA": "RNA", "RNA_ONLY": "RNA", "GEX": "RNA", "SCRNA": "RNA", "SCRNA_SEQ": "RNA",
    "ATAC": "ATAC", "ATAC_ONLY": "ATAC", "SCATAC": "ATAC", "SCATAC_SEQ": "ATAC",
    "RNA_ATAC": "RNA_ATAC", "RNA+ATAC": "RNA_ATAC", "MULTIOME": "RNA_ATAC",
    "RNA_ADT": "RNA_ADT", "RNA+ADT": "RNA_ADT", "CITE_SEQ": "RNA_ADT",
    "RNA_ATAC_ADT": "RNA_ATAC_ADT", "RNA+ATAC+ADT": "RNA_ATAC_ADT",
    "ADT": "ADT", "UNKNOWN": "UNKNOWN",
}
_RNA_COUNTS = ("n_cells_input", "n_cells_kept", "n_genes_kept", "n_clusters", "n_unknown")
_INSPECTION_COUNTS = (
    "n_cells", "n_features", "n_genes", "n_peaks", "n_samples", "n_paired_cells", "n_adt_features",
    "n_rna_features", "n_atac_features", "n_barcodes", "nnz", "rna_features", "atac_features",
    "adt_features", "n_rna", "n_atac", "n_adt", "n_barcodes_rna", "n_barcodes_atac", "n_barcodes_shared",
    "n_gene_expression", "n_features_total", "n_nonzero",
)
_NETWORK_COUNTS = (
    "cells", "rna_genes_for_aucell", "db_covered_variable_genes", "candidate_tfs", "grn_targets",
    "targets_with_edges", "adjacencies", "modules", "enriched_motif_rows", "regulons", "regulon_target_rows",
)
_ROLES = ("system", "user", "assistant")
_PRIVATE_PATTERNS = re.compile(
    r"(?i)(?:\b[a-z]:[\\/]|\\\\[^\s]|file://|(?<!\w)(?:\.\.?[\\/]|/(?:home|users|tmp|mnt|opt)/)|"
    r"\b[acgtn]{12,32}-[0-9]+\b|traceback \(most recent call last\):)"
)


class ChatError(ValueError):
    """A chat failure with a displayable, non-sensitive explanation."""


@dataclass(frozen=True)
class ChatSettings:
    base_url: str
    model: str
    api_key: str = field(repr=False)
    thinking: bool = True


def _coded_summary(source, count_keys):
    if not isinstance(source, dict):
        return {}
    result = {}
    for name in count_keys:
        value = source.get(name)
        if type(value) is int and 0 <= value <= 10**12:
            result[name] = value
    status = source.get("status")
    if isinstance(status, str) and status in _STATUSES:
        result["status"] = status
    modality = source.get("modality")
    if isinstance(modality, str):
        code = _MODALITIES.get(modality.strip().upper().replace("-", "_"))
        if code is not None:
            result["modality"] = code
    return result


def public_summary(summary: dict, inspection: dict | None = None) -> dict:
    """Select only named aggregate integer counts and fixed status/modality codes."""
    result = _coded_summary(summary, _RNA_COUNTS)
    if isinstance(summary, dict):
        profile = summary.get("annotation_profile")
        if profile in ("pbmc", "exploratory"):
            result["annotation_profile"] = profile
        check_rows = summary.get("checks")
        if isinstance(check_rows, list):
            result["qc_checks"] = {
                status: sum(isinstance(row, dict) and row.get("status") == status for row in check_rows)
                for status in _STATUSES
            }
        network = _coded_summary(summary.get("network"), _NETWORK_COUNTS)
        for name, value in _coded_summary(summary.get("grn_metrics"), _NETWORK_COUNTS).items():
            network.setdefault(name, value)
        if network:
            result["network"] = network
        if "modality" not in result and any(name in result for name in _RNA_COUNTS):
            result["modality"] = "RNA"
    details = _coded_summary(inspection, _INSPECTION_COUNTS)
    if details:
        known_rna = details.get("n_gene_expression", 0)
        if "modality" not in details and known_rna > 0 and known_rna == details.get("n_features_total"):
            details["modality"] = "RNA"
        result["inspection"] = details
    return result


def _endpoint(base_url):
    invalid = "接口地址需要是有效的 HTTPS 地址，或回环地址上的 HTTP 接口。地址中只能包含主机、端口和 API 路径。"
    if not isinstance(base_url, str) or len(base_url) > 512 or re.search(r"[\s\x00-\x1f\x7f\\?#]", base_url):
        raise ChatError(invalid)
    try:
        parts = urlsplit(base_url)
        port = parts.port
        host = parts.hostname
    except ValueError:
        raise ChatError(invalid) from None
    hostname_format = r"(?:[a-zA-Z0-9.-]+|\[[a-fA-F0-9:.]+\])(?::[0-9]{1,5})?"
    if (parts.scheme not in ("https", "http") or not host or port == 0
            or not re.fullmatch(hostname_format, parts.netloc)):
        raise ChatError(invalid)
    try:
        address = ip_address(host)
    except ValueError:
        address = None
        valid_label = r"[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?"
        if len(host) > 253 or not all(re.fullmatch(valid_label, label) for label in host.split(".")):
            raise ChatError(invalid) from None
    if "%" in host:
        raise ChatError(invalid)
    loopback = host == "localhost" or (address is not None and address.is_loopback)
    if parts.scheme == "http" and not loopback:
        raise ChatError("外部接口必须使用 HTTPS。HTTP 仅支持本机回环接口。")

    path = parts.path.rstrip("/")
    if path and (not re.fullmatch(r"(?:/[a-zA-Z0-9_~.\-]+)+", path)
                 or any(segment in (".", "..") for segment in path.split("/"))):
        raise ChatError(invalid)
    if not path.endswith("/chat/completions"):
        path += "/chat/completions"
    connect_host = "127.0.0.1" if parts.scheme == "http" and host == "localhost" else host
    return parts.scheme, connect_host, port, path, loopback


def _message_payload(messages, api_key):
    if not isinstance(messages, list) or not 1 <= len(messages) <= MAX_MESSAGES:
        raise ChatError(f"每次请求需要 1 至 {MAX_MESSAGES} 条对话消息。")
    clean = []
    total = 0
    for message in messages:
        if not isinstance(message, dict) or set(message) != {"role", "content"}:
            raise ChatError("对话仅接收角色和文本消息字段。")
        role, content = message["role"], message["content"]
        if role not in _ROLES or not isinstance(content, str) or not content.strip():
            raise ChatError("无法发送空消息或不支持的消息角色。")
        try:
            size = len(content.encode("utf-8"))
        except UnicodeError:
            raise ChatError("对话包含无法编码的文本。") from None
        total += size
        if size > MAX_MESSAGE_BYTES or total > MAX_CONVERSATION_BYTES:
            raise ChatError("对话文本超出发送限制。请缩短内容或开始新对话。")
        if (api_key and api_key in content) or _PRIVATE_PATTERNS.search(content):
            raise ChatError("消息包含疑似密钥、文件路径、细胞条形码或运行日志。请移除后重试。")
        clean.append({"role": role, "content": content})
    if clean[-1]["role"] != "user":
        raise ChatError("最后一条消息需要是用户问题。")
    return clean


def _status_error(status):
    if 300 <= status < 400:
        return "接口返回重定向。请填写最终 API 地址后重试。"
    if status in (401, 403):
        return f"接口拒绝鉴权（HTTP {status}）。请核对 API Key 和模型访问权限。"
    if status == 402:
        return "接口提示余额不足（HTTP 402）。请在服务商控制台查看 API 账户余额。"
    if status == 429:
        return "接口请求受限（HTTP 429）。请检查额度或稍后重试。"
    return f"接口请求失败（HTTP {status}）。请核对接口地址和模型，或稍后重试。"


def _read_response(response, deadline):
    data = bytearray()
    while len(data) <= MAX_RESPONSE_BYTES:
        if monotonic() >= deadline:
            raise TimeoutError
        chunk = response.read1(min(65_536, MAX_RESPONSE_BYTES + 1 - len(data)))
        if not chunk:
            return data
        data.extend(chunk)
    raise ChatError("接口返回数据超过大小限制。")


def _request_json(connection, method, path, headers, body=None):
    deadline = monotonic() + REQUEST_TIMEOUT
    try:
        connection.request(method, path, body=body, headers=headers)
        response = connection.getresponse()
        if response.status != 200:
            raise ChatError(_status_error(response.status))
        return json.loads(_read_response(response, deadline))
    except TimeoutError:
        raise ChatError("等待接口响应超时。请检查网络、尝试关闭思考模式或稍后重试。") from None
    except (OSError, HTTPException):
        raise ChatError("无法连接接口。请核对地址、网络连接和 HTTPS 证书。") from None
    except ChatError:
        raise
    except ValueError:
        raise ChatError("接口返回的内容不是有效的 JSON。") from None
    finally:
        connection.close()


def check_deepseek_balance(settings: ChatSettings) -> bool:
    """Read only the official account's availability flag, without a generation request."""
    scheme, host, port, _, _ = _endpoint(settings.base_url)
    if scheme != "https" or host != "api.deepseek.com" or port not in (None, 443):
        raise ChatError("余额检测适用于 DeepSeek 官方 API 地址。")
    key = settings.api_key
    if not isinstance(key, str) or not re.fullmatch(r"[!-~]{1,2048}", key):
        raise ChatError("请先填写有效的 DeepSeek API Key。")
    body = _request_json(HTTPSConnection(host, port=port, timeout=REQUEST_TIMEOUT), "GET", "/user/balance",
                         {"Accept": "application/json", "Authorization": f"Bearer {key}"})
    if not isinstance(body, dict) or type(body.get("is_available")) is not bool:
        raise ChatError("余额接口未返回可用状态。")
    return body["is_available"]


def send_chat(settings: ChatSettings, messages: list[dict[str, str]], *, json_response: bool = False) -> str:
    """Send a bounded text request to the configured endpoint and return final text."""
    scheme, host, port, path, loopback = _endpoint(settings.base_url)
    model = settings.model
    api_key = settings.api_key
    if not isinstance(model, str) or not re.fullmatch(r"[a-zA-Z0-9_.:/\-]{1,128}", model):
        raise ChatError("请输入有效的模型 ID。")
    if not isinstance(api_key, str) or (api_key and not re.fullmatch(r"[!-~]{1,2048}", api_key)):
        raise ChatError("API Key 格式无效。请检查粘贴的内容。")
    if not loopback and not api_key:
        raise ChatError("请先填写 API Key。")
    if api_key and (api_key in settings.base_url or api_key in model):
        raise ChatError("接口地址和模型 ID 中不能包含 API Key。")
    body = {
        "model": model, "messages": _message_payload(messages, api_key),
        "stream": False, "max_tokens": MAX_REPLY_TOKENS,
    }
    if json_response:
        body["response_format"] = {"type": "json_object"}
    if host == "api.deepseek.com":
        body["thinking"] = {"type": "enabled" if settings.thinking else "disabled"}
    headers = {"Content-Type": "application/json; charset=utf-8", "Accept": "application/json"}
    if api_key:
        headers["Authorization"] = f"Bearer {api_key}"
    body_bytes = json.dumps(body, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    connection_class = HTTPSConnection if scheme == "https" else HTTPConnection
    completion = _request_json(connection_class(host, port=port, timeout=REQUEST_TIMEOUT), "POST", path, headers, body_bytes)
    try:
        message = completion["choices"][0]["message"]
        content = message["content"]
    except (ValueError, IndexError, KeyError, TypeError):
        raise ChatError("接口返回的格式不是 OpenAI 兼容文本回复。") from None
    if not isinstance(content, str) or not content.strip():
        raise ChatError("接口没有返回可显示的正文。可关闭思考模式后重试。")
    try:
        if len(content.encode("utf-8")) > MAX_REPLY_BYTES:
            raise ChatError("接口返回的正文超过显示限制。")
    except UnicodeError:
        raise ChatError("接口返回的正文包含无法显示的文本。") from None
    if api_key:
        content = content.replace(api_key, "[已隐去]")
    return content.strip()
