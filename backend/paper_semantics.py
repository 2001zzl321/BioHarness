"""Offline bilingual retrieval. The basis is fitted only to trusted method cards."""
from collections import Counter
from functools import lru_cache
from math import log, sqrt


def _unit(weights):
    norm = sqrt(sum(v*v for v in weights)) or 1
    return tuple(v/norm for v in weights)


class TopicIndex:
    def __init__(self, rows):
        self.topics = [name for name, terms in rows]
        counts = Counter(k for name, terms in rows for k in terms)
        self.lookup = {}
        for i, (name, terms) in enumerate(rows):
            for term in terms:
                weight = log((len(rows)+1)/(counts[term]+1)) * terms[term]
                if weight:
                    self.lookup.setdefault(term, []).append((i, weight))
        # SVD via the small document Gram matrix. No private documents enter training.
        self.basis = ()
        try:
            import numpy as np
            gram = np.zeros((len(rows), len(rows)))
            for entries in self.lookup.values():
                for i, a in entries:
                    for j, b in entries:
                        gram[i, j] += a*b
            norms = np.sqrt(np.maximum(gram.diagonal(), 1))
            values, vectors = np.linalg.eigh(gram / np.outer(norms, norms))
            self.basis = (vectors[:, -18:] / np.sqrt(np.maximum(values[-18:], 1e-8)) / norms[:, None]).T.tolist()
        except ImportError:
            # A minimal HTTP service may run apart from the desktop analysis runtime.
            pass

    @lru_cache(maxsize=4096)
    def project(self, words):
        sim = [0.0] * len(self.topics)
        for term in words:
            for i, weight in self.lookup.get(term, ()):
                sim[i] += weight
        if not any(sim):
            return (), ()
        main = tuple(sorted((i for i in range(len(sim)) if sim[i] >= .52*max(sim)),
                            key=lambda i: (-sim[i], i))[:4])
        coords = [sum(a*b for a,b in zip(sim,row)) for row in self.basis] if self.basis else sim
        return main, _unit(coords)

    def related(self, query, document):
        q, a = query
        d, b = document
        hits = [self.topics[i] for i in q if i in d]
        score = sum(x*y for x,y in zip(a,b))
        return (score, hits[:2]) if hits and score > .22 else (0.0, [])
