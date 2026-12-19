"""Text-only PDF worker. Never open a filename supplied by the browser."""
import io
import json
import sys
from pathlib import Path


def extract(data):
    # The portable Python interpreter has its own ._pth and an isolated web overlay.
    web = Path(__file__).resolve().parents[2] / 'runtime' / 'web-packages'
    if web.is_dir():
        sys.path.insert(0, str(web))
    from pypdf import PdfReader, overwrite_configuration
    overwrite_configuration(jbig2dec_binary=None, maximum_declared_stream_length=16_000_000,
                            array_based_stream_maximum_output_length=8_000_000,
                            zlib_maximum_output_length=8_000_000, lzw_maximum_output_length=8_000_000,
                            page_tree_maximum_entries=2500, stream_parsing_work_maximum_count=300_000)
    pdf = PdfReader(io.BytesIO(data))
    if pdf.is_encrypted:
        return {'error': 'encrypted'}
    remaining, pages = 300_000, []
    partial = len(pdf.pages) > 80
    for i in range(min(80, len(pdf.pages))):
        if remaining <= 0:
            partial = True
            break
        try:
            page = pdf.pages[i]
            content = page.get_contents()
            if content is None:
                continue
            if len(content.get_data()) > 3_000_000:
                partial = True
                continue
            text = page.extract_text().replace('\x00', '').strip()
        except Exception:
            partial = True
            continue
        if text:
            partial |= len(text) > remaining
            pages.append([i + 1, text[:remaining]])
            remaining -= len(text)
    return {'pages': pages, 'partial': partial} if pages else {'error': 'no_text'}


if __name__ == '__main__':
    try:
        raw = sys.stdin.buffer.read(12 * 1024 * 1024 + 1)
        result = extract(raw) if raw.startswith(b'%PDF-') and len(raw) <= 12 * 1024 * 1024 else {'error': 'invalid'}
    except ImportError:
        result = {'error': 'unavailable'}
    except Exception:
        result = {'error': 'invalid'}
    print(json.dumps(result))
