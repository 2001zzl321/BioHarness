"""Focused count matrix and RNA-slice regression tests."""

import hashlib

import pytest

from backend.skills import _project_rna_h5, plan_rna, verify_rna


h5py = pytest.importorskip("h5py")
np = pytest.importorskip("numpy")


def make_mixed(path, *, linked=False):
    strings = h5py.string_dtype(encoding="utf-8")
    with h5py.File(path, "w") as handle:
        matrix = handle.create_group("matrix")
        matrix.create_dataset("shape", data=[5, 20])
        if linked:
            matrix["data"] = h5py.ExternalLink("nonexistent.h5", "/data")
        else:
            matrix.create_dataset("data", data=[7.0, 2.0, 4.0, 11.0, 9.0, 3.0])
        matrix.create_dataset("indices", data=[0, 1, 2, 1, 2, 4])
        matrix.create_dataset("indptr", data=[0, 3, 6] + [6] * 18)
        matrix.create_dataset("barcodes", data=[f"barcode-{i}" for i in range(20)], dtype=strings)
        features = matrix.create_group("features")
        features.create_dataset("id", data=["g1", "p1", "g2", "g3", "p2"], dtype=strings)
        features.create_dataset("name", data=["MT-A", "chr1:1-2", "B", "C", "chr2:1-2"], dtype=strings)
        features.create_dataset("feature_type", data=["Gene Expression", "Peaks", "Gene Expression", "Gene Expression", "Peaks"], dtype=strings)
        features.create_dataset("genome", data=["hg38"] * 5, dtype=strings)


def test_mixed_vlen_h5_projection_preserves_hash_and_csc(tmp_path):
    original, selected = tmp_path / "original.h5", tmp_path / "rna.h5"
    make_mixed(original)
    old_bytes = original.read_bytes()
    gate = verify_rna({"h5": original}, {"source_root": tmp_path})
    assert gate["status"] == "WARN"
    assert (gate["n_features_total"], gate["n_features"], gate["n_cells"]) == (5, 3, 20)
    assert (gate["n_stored_values_total"], gate["n_stored_values"], gate["mitochondrial_features"]) == (6, 3, 1)
    assert gate["rna_projection"] == "gene_expression_only"
    preview = plan_rna(gate, {"min_genes": 1, "max_genes": 3})
    assert preview["accepted_input"]["original_sha256"] == hashlib.sha256(old_bytes).hexdigest()
    result = _project_rna_h5(original, selected, gate["n_stored_values"])
    assert result["sha256"] == hashlib.sha256(selected.read_bytes()).hexdigest()
    assert original.read_bytes() == old_bytes
    with h5py.File(selected, "r") as handle:
        matrix = handle["matrix"]
        assert matrix["shape"][:].tolist() == [3, 20]
        assert matrix["features/id"][:].tolist() == [b"g1", b"g2", b"g3"]
        assert matrix["indices"][:].tolist() == [0, 1, 1]
        assert matrix["data"][:].tolist() == [7, 4, 9]
        assert matrix["indptr"][:].tolist() == [0, 2, 3] + [3] * 18
    assert verify_rna({"h5": selected})["rna_projection"] == "identity"


def test_h5_limit_diagnostics_and_external_link_rejection(tmp_path):
    linked = tmp_path / "link.h5"
    make_mixed(linked, linked=True)
    assert verify_rna({"h5": linked})["status"] == "BLOCK"
    sample = tmp_path / "above_limit.h5"
    make_mixed(sample)
    with h5py.File(sample, "r+") as handle:
        handle["matrix/shape"][:] = [500_001, 20]
    blocked = verify_rna({"h5": sample})
    assert blocked["status"] == "BLOCK" and "500,001" in blocked["detail"]
    assert blocked["code"] == "H5_MATRIX_LIMIT"
    assert blocked["observed"]["n_features_total"] == 500_001
    assert blocked["limits"]["n_features_total"] == 500_000
