"""Bounded Chat Completions function transport. This module does not execute tools."""

from __future__ import annotations

import json
import math
import re

import chat_api
from chat_api import ChatError, ChatSettings


MAX_TOOLS = 8
MAX_CALLS_PER_TURN = 4
MAX_ARGUMENT_BYTES = 3_000
MAX_TOOL_DEFINITION_BYTES = 12_000
_NAME = re.compile(r"[A-Za-z0-9_-]{1,64}")
_CALL_ID = re.compile(r"[A-Za-z0-9_-]{1,128}")
_PRIVATE_TEXT = re.compile(
    r"(?i)(?<![\w:/])/[\w.~\-]+(?:[/\\][\w.~\-]+)*|"
    r"\b(?:sk-[a-z0-9_\-]{12,}|bearer\s+\S{10,}|AKIA[A-Z0-9]{16})\b"
)
_PRIVATE_FIELDS = {
    "api_key", "authorization", "credentials", "credential", "password", "secret", "private_key", "token",
    "path", "input_path", "output_path", "file", "filename", "directory", "workspace", "cwd", "raw_data",
    "barcodes", "barcode", "sample_name", "sample_id", "donor_id", "job_id", "run_id",
    "logs", "log", "stdout", "stderr", "console",
}


def _safe_text(text, key, limit):
    if not isinstance(text, str):
        raise ChatError("工具对话需要有效的文本字段。")
    try:
        size = len(text.encode("utf-8"))
    except UnicodeError:
        raise ChatError("工具对话中有无法编码的文本。") from None
    if size > limit:
        raise ChatError("工具对话文本超出长度限制。")
    if (key and key in text) or chat_api._PRIVATE_PATTERNS.search(text) or _PRIVATE_TEXT.search(text):
        raise ChatError("工具对话含疑似文件路径、密钥或其他本地敏感信息，已停止发送。")
    return text


def _safe_json(value, key, depth=0):
    if depth > 12:
        raise ChatError("工具消息的 JSON 层级过深。")
    if isinstance(value, dict):
        if len(value) > 128:
            raise ChatError("工具消息的 JSON 字段过多。")
        for name, item in value.items():
            _safe_text(name, key, 128)
            if name.casefold().replace("-", "_") in _PRIVATE_FIELDS:
                raise ChatError("工具消息包含不允许发送的本地字段。")
            _safe_json(item, key, depth + 1)
    elif isinstance(value, list):
        if len(value) > 128:
            raise ChatError("工具消息的 JSON 项目过多。")
        for item in value:
            _safe_json(item, key, depth + 1)
    elif isinstance(value, str):
        _safe_text(value, key, chat_api.MAX_MESSAGE_BYTES)
    elif value is None or type(value) in (bool, int):
        return
    elif type(value) is not float or not math.isfinite(value):
        raise ChatError("工具消息包含无法发送的 JSON 数值。")


def _unique_keys(pairs):
    result = {}
    for name, value in pairs:
        if name in result:
            raise ChatError("工具 JSON 中有重复字段。")
        result[name] = value
    return result


def _json_object(text, key, limit):
    text = _safe_text(text, key, limit)
    try:
        obj = json.loads(text, object_pairs_hook=_unique_keys)
    except ChatError:
        raise
    except (ValueError, RecursionError):
        raise ChatError("工具参数或返回值不是有效的 JSON 对象。") from None
    if not isinstance(obj, dict):
        raise ChatError("工具参数或返回值需要是 JSON 对象。")
    _safe_json(obj, key)
    return obj


def _json_bytes(value):
    try:
        return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False).encode("utf-8")
    except (ValueError, TypeError, RecursionError):
        raise ChatError("工具请求包含无法编码的字段。") from None


def _validate_tools(tools, key):
    if not isinstance(tools, list) or not 1 <= len(tools) <= MAX_TOOLS:
        raise ChatError(f"工具对话每次需要声明 1 至 {MAX_TOOLS} 个函数。")
    definitions = {}
    for tool in tools:
        if not isinstance(tool, dict) or set(tool) != {"type", "function"} or tool["type"] != "function":
            raise ChatError("工具对话仅支持已声明的函数工具。")
        spec = tool["function"]
        if not isinstance(spec, dict) or not spec.keys() <= {"name", "description", "parameters", "strict"}:
            raise ChatError("工具声明的函数字段无效。")
        name, parameters = spec.get("name"), spec.get("parameters")
        if not isinstance(name, str) or not _NAME.fullmatch(name) or name in definitions:
            raise ChatError("工具名称无效或有重复。")
        if not isinstance(parameters, dict) or parameters.get("type") != "object":
            raise ChatError("函数工具需要声明 JSON 对象参数。")
        definitions[name] = parameters
    _safe_json(tools, key)
    if len(_json_bytes(tools)) > MAX_TOOL_DEFINITION_BYTES:
        raise ChatError("工具声明超过长度限制。")
    return definitions


def _validate_arguments(args, schema):
    """Apply the narrow typed subset used by local read and draft tools."""
    mismatch = "模型的函数参数与已声明的字段、类型或选项不一致。"
    if not isinstance(schema, dict):
        raise ChatError(mismatch)
    kind = schema.get("type")
    if kind == "object":
        properties = schema.get("properties", {})
        required = schema.get("required", [])
        if (not isinstance(args, dict) or not isinstance(properties, dict) or not isinstance(required, list)
                or not args.keys() <= properties.keys() or any(name not in args for name in required)):
            raise ChatError(mismatch)
        for name, child in args.items():
            _validate_arguments(child, properties[name])
        return
    if kind == "array":
        if not isinstance(args, list):
            raise ChatError(mismatch)
        for child in args:
            _validate_arguments(child, schema.get("items"))
        return
    enum = schema.get("enum")
    if enum is not None and (not isinstance(enum, list) or not any(type(args) is type(item) and args == item for item in enum)):
        raise ChatError(mismatch)
    typed = (
        (kind == "integer" and type(args) is int)
        or (kind == "number" and type(args) in (int, float))
        or (kind == "boolean" and type(args) is bool)
        or (kind == "string" and isinstance(args, str) and enum is not None)
        or (kind == "null" and args is None)
    )
    if not typed:
        raise ChatError(mismatch)


def _read_calls(calls, definitions, used_ids, key):
    if calls in (None, []):
        return []
    if not isinstance(calls, list) or len(calls) > MAX_CALLS_PER_TURN:
        raise ChatError("模型的单轮工具调用数量无效。")
    result = []
    for call in calls:
        if not isinstance(call, dict) or call.get("type") != "function" or not isinstance(call.get("function"), dict):
            raise ChatError("工具回复中出现不支持的调用类型。")
        identifier = call.get("id")
        if not isinstance(identifier, str) or not _CALL_ID.fullmatch(identifier) or identifier in used_ids:
            raise ChatError("工具调用 ID 无效或重复。")
        _safe_text(identifier, key, 128)
        name = call["function"].get("name")
        if not isinstance(name, str) or name not in definitions:
            raise ChatError("模型请求了本次未声明的函数。")
        arguments = call["function"].get("arguments")
        decoded = _json_object(arguments, key, MAX_ARGUMENT_BYTES)
        _validate_arguments(decoded, definitions[name])
        used_ids.add(identifier)
        result.append({"id": identifier, "type": "function", "function": {"name": name, "arguments": arguments}})
    return result


def _assistant_message(raw, definitions, used_ids, key):
    calls = _read_calls(raw.get("tool_calls"), definitions, used_ids, key)
    content = raw.get("content")
    if content is not None:
        _safe_text(content, key, chat_api.MAX_MESSAGE_BYTES)
    if not calls and not (isinstance(content, str) and content.strip()):
        raise ChatError("接口没有返回可显示的正文或有效的函数调用。")
    response = {"role": "assistant", "content": content}
    if calls:
        response["tool_calls"] = calls
    return response


def _history(messages, definitions, key):
    if not isinstance(messages, list) or not 1 <= len(messages) <= chat_api.MAX_MESSAGES:
        raise ChatError("工具对话消息数超出限制。请开始新对话。")
    sanitized = []
    used_ids = set()
    pending = set()
    expected = "user"
    for index, raw in enumerate(messages):
        if not isinstance(raw, dict):
            raise ChatError("工具对话历史消息格式无效。")
        role = raw.get("role")
        if index == 0 and role == "system" and raw.keys() == {"role", "content"}:
            message = {"role": role, "content": _safe_text(raw["content"], key, chat_api.MAX_MESSAGE_BYTES)}
        elif role == "user" and expected == "user" and raw.keys() == {"role", "content"}:
            content = _safe_text(raw["content"], key, chat_api.MAX_MESSAGE_BYTES)
            if not content.strip():
                raise ChatError("用户问题不能为空。")
            message, expected = {"role": role, "content": content}, "assistant"
        elif (role == "assistant" and expected == "assistant" and "content" in raw
                and raw.keys() <= {"role", "content", "tool_calls"}):
            message = _assistant_message(raw, definitions, used_ids, key)
            pending = {call["id"] for call in message.get("tool_calls", [])}
            expected = "tool" if pending else "user"
        elif role == "tool" and expected == "tool" and raw.keys() == {"role", "tool_call_id", "content"}:
            identifier = raw["tool_call_id"]
            if not isinstance(identifier, str) or identifier not in pending:
                raise ChatError("工具结果没有对应的未完成调用 ID。")
            _json_object(raw["content"], key, chat_api.MAX_MESSAGE_BYTES)
            pending.remove(identifier)
            message = {"role": role, "tool_call_id": identifier, "content": raw["content"]}
            expected = "tool" if pending else "assistant"
        else:
            raise ChatError("工具对话历史顺序无效。函数调用后需紧接所有对应结果。")
        sanitized.append(message)
    if expected != "assistant":
        raise ChatError("请先提供用户问题或补齐本轮函数返回值。")
    if len(_json_bytes(sanitized)) > chat_api.MAX_CONVERSATION_BYTES:
        raise ChatError("工具对话长度超过限制。请开始新对话。")
    return sanitized, used_ids


def send_turn(settings: ChatSettings, messages: list[dict], tools: list[dict]) -> dict:
    """Request one actual model turn and return validated assistant fields for continuation."""
    scheme, host, port, path, loopback = chat_api._endpoint(settings.base_url)
    model, key = settings.model, settings.api_key
    if not isinstance(model, str) or not re.fullmatch(r"[A-Za-z0-9_.:/\-]{1,128}", model):
        raise ChatError("请输入有效的模型 ID。")
    if not isinstance(key, str) or (key and not re.fullmatch(r"[!-~]{1,2048}", key)):
        raise ChatError("API Key 格式无效。")
    if not loopback and not key:
        raise ChatError("请先填写 API Key。")
    if key and (key in settings.base_url or key in model):
        raise ChatError("接口地址和模型 ID 中不能包含 API Key。")
    definitions = _validate_tools(tools, key)
    history, used_ids = _history(messages, definitions, key)
    body = {
        "model": model, "messages": history, "tools": tools, "stream": False,
        "max_tokens": chat_api.MAX_REPLY_TOKENS,
    }
    if host == "api.deepseek.com":
        # DeepSeek thinking-mode tool rounds require forwarding complete reasoning text.
        # Turn that mode off to avoid retaining or resending that extra text.
        body["thinking"] = {"type": "disabled"}
    headers = {"Content-Type": "application/json; charset=utf-8", "Accept": "application/json"}
    if key:
        headers["Authorization"] = f"Bearer {key}"
    connection_class = chat_api.HTTPSConnection if scheme == "https" else chat_api.HTTPConnection
    connection = connection_class(host, port=port, timeout=chat_api.REQUEST_TIMEOUT)
    response = chat_api._request_json(connection, "POST", path, headers, _json_bytes(body))
    try:
        choice = response["choices"][0]
        raw = choice["message"]
    except (IndexError, KeyError, TypeError):
        raise ChatError("接口没有返回 OpenAI 兼容的工具回复。") from None
    if not isinstance(raw, dict) or raw.get("role", "assistant") != "assistant":
        raise ChatError("接口返回的工具回复角色无效。")
    if choice.get("finish_reason") not in (None, "stop", "tool_calls"):
        raise ChatError("工具回复未完整生成。请缩短问题或重试。")
    result = _assistant_message(raw, definitions, used_ids, key)
    if choice.get("finish_reason") == "tool_calls" and "tool_calls" not in result:
        raise ChatError("接口没有返回完整的函数调用。")
    return result
