"""Opt-in donor hints from unambiguous, complete and locally cached GEO RNA titles."""
import json
import re
from pathlib import Path

def suggest(root, title, sample_ids):
    # Narrow grammar by design: do not infer donor, arm, or sample type from substrings.
    gse=set(re.findall(r'(?<![a-z0-9])GSE[1-9]\d{2,9}(?![a-z0-9])',str(title).upper(),re.I))
    if len(gse)!=1 or not sample_ids or len(set(sample_ids))!=len(sample_ids):
        return None
    accession=gse.pop()
    root=Path(root).resolve()
    path=root/'geo_context'/'cache'/(accession+'.json')
    try:
        if path.resolve()!=path or not path.is_file() or path.stat().st_size>12_000_000:
            return None
        src=json.loads(path.read_text('utf-8-sig'))
        if (not isinstance(src,dict) or src.get('accession')!=accession
            or src.get('coverage',{}).get('complete') is not True
            or src.get('sample_count')!=len(src['samples'])):
            return None
        lookup={}
        for entry in src['samples']:
            if entry.get('assay')!=['RNA-Seq'] or not re.fullmatch(r'GSM[1-9]\d{1,12}',entry.get('accession','')):
                continue
            name=entry.get('title','').strip()
            # An exact GSM or the entire library token at the end of a scRNA title.
            match=re.search(r'(?:^|[,\s])(?:Patient|Donor)[_ -](\d{1,10})_([A-Za-z0-9.-]{2,80})_(?:sc)?RNA(?:-seq)?$',name,re.I)
            if not match:
                continue
            key,alias=match.groups()
            for sid in {alias,entry['accession']} & set(sample_ids):
                if sid in lookup:
                    return None
                lookup[sid]=dict(donor='D'+str(int(key)),gsm=entry['accession'])
        if len(lookup)!=len(sample_ids) or len({x['gsm'] for x in lookup.values()})!=len(lookup):
            return None
        return dict(accession=accession,by_sample=lookup,donors=len({x['donor'] for x in lookup.values()}))
    except (KeyError,OSError,ValueError,TypeError,AttributeError):
        return None

