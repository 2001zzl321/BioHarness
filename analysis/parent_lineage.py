"""Bounded parent/subtype label rules for previously selected RNA populations.

The rules describe archive-label compatibility. RNA expression and reference
mentions still need review before a biological subtype can be assigned.
"""

import re


VERSION = 1
_UNKNOWN = {"", "unknown", "unknown subtype", "unassigned", "unresolved", "未定", "未定型", "待复核", "未知"}
# Each node has one operational parent and a fixed list of accepted label spellings.
_NODES = {
    "epithelial": (None, "Epithelial cell", "Epithelial", "Epithelial cells", "Epitheliocyte", "上皮细胞"),
    "ductal": ("epithelial", "Ductal cell", "Ductal epithelial cell", "Pancreatic ductal cell", "Pancreatic ductal epithelial cell"),
    "acinar": ("epithelial", "Acinar cell", "Acinar epithelial cell", "Pancreatic acinar cell"),
    "goblet": ("epithelial", "Goblet cell", "Goblet cells", "Intestinal goblet cell", "杯状细胞"),
    "tuft": ("epithelial", "Tuft cell", "Brush cell", "Intestinal tuft cell", "Tuft epithelial cell"),
    "enterocyte": ("epithelial", "Enterocyte", "Absorptive enterocyte", "Intestinal enterocyte", "Intestinal absorptive cell"),
    "paneth": ("epithelial", "Paneth cell"),
    "intestinal_stem": ("epithelial", "Intestinal stem cell", "Intestinal epithelial stem cell", "Intestinal crypt stem cell"),
    "intestinal_ta": ("epithelial", "Intestinal transit amplifying cell", "Transit amplifying epithelial cell"),
    "epithelial_progenitor": ("epithelial", "Epithelial progenitor cell", "Epithelial precursor cell"),
    "ciliated_epithelial": ("epithelial", "Ciliated epithelial cell", "Ciliated columnar epithelial cell", "Airway ciliated epithelial cell"),
    "basal_epithelial": ("epithelial", "Basal epithelial cell", "Airway basal cell", "Basal cell of epithelium"),
    "club": ("epithelial", "Club cell", "Clara cell", "Bronchiolar club cell"),
    "keratinocyte": ("epithelial", "Keratinocyte", "Epidermal keratinocyte"),
    "alveolar_epithelial": ("epithelial", "Alveolar epithelial cell", "Pneumocyte"),
    "at1": ("alveolar_epithelial", "Type I pneumocyte", "Alveolar type 1 cell", "Alveolar type I epithelial cell", "AT1 cell"),
    "at2": ("alveolar_epithelial", "Type II pneumocyte", "Alveolar type 2 cell", "Alveolar type II epithelial cell", "AT2 cell"),
    "cholangiocyte": ("epithelial", "Cholangiocyte", "Biliary epithelial cell"),
    "urothelial": ("epithelial", "Urothelial cell", "Urothelial epithelial cell"),
    "enteroendocrine": ("epithelial", "Enteroendocrine cell", "Intestinal enteroendocrine cell"),
    "endocrine": (None, "Endocrine cell", "Endocrine cells", "内分泌细胞"),
    "alpha": ("endocrine", "Pancreatic alpha cell", "Pancreatic A cell", "Islet alpha cell"),
    "beta": ("endocrine", "Pancreatic beta cell", "Pancreatic B cell", "Islet beta cell"),
    "delta": ("endocrine", "Pancreatic delta cell", "Islet delta cell"),
    "immune": (None, "Leukocyte", "Leukocytes", "Immune cell", "Immune cells", "White blood cell", "白细胞", "免疫细胞"),
    "lymphoid": ("immune", "Lymphocyte", "Lymphoid cell", "Lymphocytes"),
    "tnk": ("lymphoid", "T/NK cell", "T/NK cells", "T NK cell"),
    "t": ("tnk", "T cell", "T cells", "T lymphocyte", "T lymphocytes", "T细胞", "T 淋巴细胞"),
    "cd4": ("t", "CD4 T cell", "CD4+ T cell", "CD4-positive T cell", "Helper T cell", "CD4-positive, alpha-beta T cell"),
    "treg": ("cd4", "Regulatory T cell", "Treg", "CD4-positive regulatory T cell", "Regulatory T cells"),
    "cd8": ("t", "CD8 T cell", "CD8+ T cell", "CD8-positive T cell", "CD8-positive, alpha-beta T cell"),
    "memory_t": ("t", "Memory T cell", "Memory T lymphocyte"),
    "naive_t": ("t", "Naive T cell", "Naïve T cell"),
    "gamma_delta_t": ("t", "Gamma-delta T cell", "Gammadelta T cell"),
    "nk": ("tnk", "Natural killer cell", "NK cell", "NK cells", "Natural killer cells"),
    "b": ("lymphoid", "B cell", "B cells", "B lymphocyte", "B lymphocytes", "B细胞", "B 淋巴细胞"),
    "memory_b": ("b", "Memory B cell", "Memory B lymphocyte"),
    "naive_b": ("b", "Naive B cell", "Naïve B cell"),
    "plasma": ("b", "Plasma cell", "Plasma cells", "Plasmocyte", "Plasmablast"),
    "myeloid": ("immune", "Myeloid cell", "Myeloid cells", "Myeloid", "髓系细胞"),
    "monocyte": ("myeloid", "Monocyte", "Monocytes", "Mono", "单核细胞"),
    "classical_mono": ("monocyte", "Classical monocyte", "Classical monocytes", "CD14 monocyte", "CD14+ monocyte"),
    "nonclassical_mono": ("monocyte", "Non-classical monocyte", "Nonclassical monocyte", "CD16 monocyte", "FCGR3A monocyte"),
    "intermediate_mono": ("monocyte", "Intermediate monocyte", "Intermediate monocytes"),
    "dendritic": ("myeloid", "Dendritic cell", "Dendritic cells", "DC", "树突状细胞"),
    "cdc1": ("dendritic", "Conventional dendritic cell type 1", "Type 1 conventional dendritic cell", "cDC1"),
    "cdc2": ("dendritic", "Conventional dendritic cell type 2", "Type 2 conventional dendritic cell", "cDC2"),
    "macrophage": ("myeloid", "Macrophage", "Macrophages", "巨噬细胞"),
    "alveolar_mac": ("macrophage", "Alveolar macrophage"),
    "kupffer": ("macrophage", "Kupffer cell"),
    "granulocyte": ("myeloid", "Granulocyte", "Granulocytes"),
    "neutrophil": ("granulocyte", "Neutrophil", "Neutrophils"),
    "eosinophil": ("granulocyte", "Eosinophil", "Eosinophils"),
    "mast": ("myeloid", "Mast cell", "Mast cells"),
    "endothelium": (None, "Endothelial cell", "Endothelial", "Endothelial cells", "内皮细胞"),
    "blood_endothelial": ("endothelium", "Blood vessel endothelial cell", "Vascular endothelial cell"),
    "arterial_endothelial": ("blood_endothelial", "Arterial endothelial cell", "Artery endothelial cell"),
    "venous_endothelial": ("blood_endothelial", "Venous endothelial cell", "Vein endothelial cell"),
    "capillary_endothelial": ("blood_endothelial", "Capillary endothelial cell"),
    "lymphatic_endothelial": ("endothelium", "Lymphatic endothelial cell", "Lymphatic vessel endothelial cell"),
    "stromal": (None, "Stromal cell", "Stromal cells", "Stromal", "间质细胞"),
    "fibroblast": ("stromal", "Fibroblast", "Fibroblasts", "成纤维细胞"),
    "myofibroblast": ("fibroblast", "Myofibroblast", "Myofibroblasts"),
    "mural": ("stromal", "Mural cell", "Mural cells"),
    "pericyte": ("mural", "Pericyte", "Pericytes", "周细胞"),
    "vascular_smc": ("mural", "Vascular smooth muscle cell", "Smooth muscle cell", "Vascular smooth muscle cells"),
}


def _label_key(label):
    return " ".join(re.sub(r"[-_,/]", " ", label.strip().casefold().replace("+", " positive ")).split())


_ALIASES = {_label_key(label): node for node, names in _NODES.items() for label in names[1:]}
_UNKNOWN = {_label_key(label) for label in _UNKNOWN}


def _ancestors(node):
    while node:
        node = _NODES[node][0]
        if node:
            yield node


def make_parent_lineage(parent_type):
    if not isinstance(parent_type, str) or _label_key(parent_type) in _UNKNOWN:
        return None
    parent_type = parent_type.strip()
    family = _ALIASES.get(_label_key(parent_type))
    return {"version": VERSION, "parent_type": parent_type, "family": family,
            "allowed_subtypes": sorted(names[1] for node, names in _NODES.items() if family in set(_ancestors(node))),
            "source": "archived_parent_population"}


def parent_lineage_from_archive(audit, obs_parent=None):
    population = audit.get("parent_population")
    if not isinstance(population, dict) and audit.get("source") != "annotated_parent_population":
        return None
    declared = make_parent_lineage(population.get("cell_type")) if isinstance(population, dict) else None
    observed = {item.strip() for item in (obs_parent if obs_parent is not None else ())
                if isinstance(item, str) and _label_key(item) not in _UNKNOWN}
    if len(observed) > 1 or (declared and observed and {_label_key(item) for item in observed} != {_label_key(declared['parent_type'])}):
        raise ValueError("归档父类型与 H5AD 中的父标签不一致。请复核原始父群后再处理。")
    return declared or (make_parent_lineage(next(iter(observed))) if observed else None)


def subtype_status(guard, label):
    key = _label_key(label) if isinstance(label, str) else ""
    if key in _UNKNOWN:
        return "unresolved"
    if key == _label_key(guard["parent_type"]):
        return "parent_or_broader"
    parent, proposed = guard["family"], _ALIASES.get(key)
    if parent is None or proposed is None:
        return "unclassified"
    if proposed == parent or proposed in set(_ancestors(parent)):
        return "parent_or_broader"
    if parent in set(_ancestors(proposed)):
        return "compatible"
    parent_branch = set(_ancestors(parent)) | {parent}
    proposed_branch = set(_ancestors(proposed)) | {proposed}
    if (("endocrine" in parent_branch and "epithelial" in proposed_branch) or
            ("epithelial" in parent_branch and "endocrine" in proposed_branch)):
        return "unclassified"
    return "conflict"


def validate_parent_label(guard, cell_type, cell_subtype):
    """Preserve the exact archived parent and require a bounded compatible subtype or blank."""
    if guard is None:
        return cell_type, cell_subtype
    parent = guard["parent_type"]
    if not isinstance(cell_type, str) or _label_key(cell_type) != _label_key(parent):
        raise ValueError(f"此结果继承父类型 {parent}。请保留父类型，并在亚型列填写兼容标签或留空。")
    status = subtype_status(guard, cell_subtype)
    if status == "unresolved":
        return parent, ""
    if status != "compatible":
        raise ValueError(f"亚型 {cell_subtype} 与父类型 {parent} 冲突、过宽或尚无规则支持。请复核证据后留空或选择兼容亚型。")
    return parent, cell_subtype.strip()


def reference_status(guard, record):
    category = subtype_status(guard, record.get("cell_name_class"))
    name = subtype_status(guard, record.get("cell_name"))
    if "conflict" in (category, name):
        return "conflict"
    return category if name in {"unresolved", "unclassified"} and category == "parent_or_broader" else name


def conflict_markers(guard):
    family = guard["family"]
    branch = set(_ancestors(family)) | {family}
    if "epithelial" in branch:
        return {"Leukocyte": ("PTPRC", "CD3D", "LST1", "MS4A1", "TYROBP")}
    if "immune" in branch:
        return {"Epithelial cell": ("EPCAM", "KRT8", "KRT18", "KRT19")}
    return {}
