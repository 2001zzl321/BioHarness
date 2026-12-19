from backend.geo_donors import suggest
import json
import pytest

def setup(root,extra=None,complete=True):
    path=root/'geo_context'/'cache'
    path.mkdir(parents=True)
    samples=[dict(accession='GSM100'+str(i),assay=['RNA-Seq'],title='Test, scRNA-seq, Patient_5_S'+str(i)+'_RNA') for i in range(2)]
    samples.append(dict(accession='GSM2000',assay=['ATAC-seq'],title='Patient_1_S0_ATAC'))
    if extra:
        samples.append(extra)
    (path/'GSE12345.json').write_text(json.dumps(dict(accession='GSE12345',samples=samples,
            sample_count=len(samples),coverage={'complete':complete})),encoding='utf8')

def test_donor_hints_only_complete_exact_matches(tmp_path):
    setup(tmp_path)
    hints=suggest(tmp_path,'GSE12345 · test',['S0','S1'])
    assert hints==dict(accession='GSE12345',donors=1,by_sample={'S0':dict(gsm='GSM1000',donor='D5'),'S1':dict(gsm='GSM1001',donor='D5')})
    assert suggest(tmp_path,'GSE12345',['GSM1001','GSM1000'])['donors']==1
    for title,ids in [('GSE12345 GSE3333',['S0','S1']),('GSE12345',['S0','S10']),('x',['S1']),('GSE12345',['S0','GSM1000'])]:
        assert suggest(tmp_path,title,ids) is None

@pytest.mark.parametrize('complete',[True,False])
def test_reject_duplicate_or_partial(tmp_path,complete):
    setup(tmp_path,dict(accession='GSM1002',title='Patient_19_S1_RNA',assay=['RNA-Seq']) if complete else None,complete)
    assert suggest(tmp_path,'GSE12345',['S0','S1']) is None

