#!/usr/bin/env python3
"""Rank-aware NCBI taxonomy lookups from an optional taxdump.

Alienist's default family/genus assignment is positional (lineage[-2]/lineage[-1]),
which is fast and needs no extra files but can land on the wrong taxonomic rank
when a lineage is unusually deep or shallow. When an NCBI taxdump directory
(nodes.dmp + names.dmp, and merged.dmp for retired taxids) is supplied, this module resolves true ranks so that
"family" and "genus" mean the family and genus, and a foreign call can be graded
by how far two taxa diverge (same genus .. cross-family .. cross-kingdom).

All of this is optional: callers fall back to the positional behaviour when no
taxdump is available.
"""

import os


# Standard Linnaean ranks, finest -> coarsest. Used to walk a lineage by rank
# and to express how far two taxa diverge.
STANDARD_RANKS = ['species', 'genus', 'family', 'order', 'class', 'phylum',
                  'kingdom', 'superkingdom']

# high-level NCBI nodes that UniProt-style lineages omit
DEFAULT_TRIM_NAMES = {'root', 'cellular organisms'}


class Taxonomy:
    """In-memory NCBI taxonomy: parent links, ranks and scientific names."""

    def __init__(self, parent, rank, names):
        self.parent = parent   # {taxid: parent_taxid}
        self.rank = rank       # {taxid: rank_string}
        self.names = names     # {taxid: scientific_name}

    # --- construction ---------------------------------------------------
    @classmethod
    def load(cls, taxdump_dir):
        """Load nodes.dmp (taxid, parent, rank) and names.dmp (scientific name), and
        merged.dmp when present. A retired taxid becomes a child of its replacement
        with no rank or name of its own, so every lookup walks through to the current
        node; without merged.dmp a retired taxid stays unknown."""
        nodes_path = os.path.join(taxdump_dir, 'nodes.dmp')
        names_path = os.path.join(taxdump_dir, 'names.dmp')
        if not (os.path.exists(nodes_path) and os.path.exists(names_path)):
            raise FileNotFoundError(
                f'Expected nodes.dmp and names.dmp in {taxdump_dir}')

        parent, rank = {}, {}
        with open(nodes_path) as fo:
            for line in fo:
                fields = [f.strip() for f in line.split('|')]
                taxid = int(fields[0])
                parent[taxid] = int(fields[1])
                # Newer NCBI taxdumps label the top rank "domain"; older ones use
                # "superkingdom". Normalise to "superkingdom" so both load the same.
                rk = fields[2]
                rank[taxid] = 'superkingdom' if rk == 'domain' else rk

        names = {}
        with open(names_path) as fo:
            for line in fo:
                fields = [f.strip() for f in line.split('|')]
                # fields: tax_id, name_txt, unique_name, name_class
                if len(fields) >= 4 and fields[3] == 'scientific name':
                    names[int(fields[0])] = fields[1]

        merged_path = os.path.join(taxdump_dir, 'merged.dmp')
        if os.path.exists(merged_path):
            with open(merged_path) as fo:
                for line in fo:
                    fields = [f.strip() for f in line.split('|')]
                    # fields: old_tax_id, new_tax_id
                    if len(fields) >= 2 and fields[0] and fields[1]:
                        parent.setdefault(int(fields[0]), int(fields[1]))
        return cls(parent, rank, names)

    # --- lookups --------------------------------------------------------
    def _ancestors(self, taxid):
        """Yield (taxid, rank) from the taxon up to the root, guarding cycles."""
        seen = set()
        current = taxid
        while current and current not in seen:
            seen.add(current)
            yield current, self.rank.get(current)
            nxt = self.parent.get(current)
            if nxt is None or nxt == current:
                break
            current = nxt

    def lineage_names(self, taxid, trim=DEFAULT_TRIM_NAMES, drop_species=False):
        """Scientific-name lineage root->leaf (including the leaf taxon).

        High-level placeholder nodes in `trim` (root, cellular organisms) are
        dropped. With `drop_species`, the species node and everything below it
        (subspecies, strain, isolate ...) are dropped too, which is the UniProt
        OC-line convention: the lineage then ends at the genus, so the positional
        family/genus rule in `parse` (lineage[-2]/lineage[-1]) reads the ranks it
        expects. A taxon above species level is unaffected. Returns [] if the
        taxid is unknown."""
        chain = []
        for tid, rk in self._ancestors(taxid):
            name = self.names.get(tid)
            if name and name not in trim:
                chain.append((name, rk))
        if drop_species:
            # chain runs leaf -> root: cut at the species node (inclusive)
            for i, (_name, rk) in enumerate(chain):
                if rk == 'species':
                    chain = chain[i + 1:]
                    break
        chain.reverse()
        return [name for name, _rk in chain]

    def rank_ancestor(self, taxid, want_rank):
        """Return the ancestor taxid at want_rank, or None if absent."""
        for tid, rk in self._ancestors(taxid):
            if rk == want_rank:
                return tid
        return None

    def name_at_rank(self, taxid, want_rank):
        """Scientific name of the ancestor at want_rank, or None."""
        tid = self.rank_ancestor(taxid, want_rank)
        return self.names.get(tid) if tid is not None else None

    def lca_taxid(self, taxids):
        """Lowest common ancestor taxid of a set of taxids (None if none known)."""
        taxids = [t for t in taxids if t in self.parent]
        if not taxids:
            return None
        chains = []
        for t in taxids:
            chain, cur, seen = [], t, set()
            while cur and cur not in seen:
                seen.add(cur)
                chain.append(cur)
                nxt = self.parent.get(cur)
                if nxt is None or nxt == cur:
                    break
                cur = nxt
            chains.append(chain)
        common = set(chains[0])
        for c in chains[1:]:
            common &= set(c)
        if not common:
            return None
        # deepest common node = the first one along any chain (chains run leaf->root)
        for node in chains[0]:
            if node in common:
                return node
        return None

    def common_rank(self, taxids):
        """Finest standard rank an organism assignment is reliable to.

        The rank of the lowest common ancestor of the tied candidates, snapped to
        the nearest standard rank at or above it (the LCA's own node may be an
        unranked clade). One taxid resolves to its own finest rank (genus/species);
        several genera in one family resolve to 'family'. Robust to gappy lineages.
        Returns None only when no taxid is known.
        """
        lca = self.lca_taxid(taxids)
        if lca is None:
            return None
        for _, rk in self._ancestors(lca):
            if rk in STANDARD_RANKS:
                return rk
        return None

    def divergence_rank(self, taxid_a, taxid_b):
        """Coarsest standard rank at which a and b diverge.

        Returns one of STANDARD_RANKS (the coarsest rank where their ancestors
        differ, i.e. how far apart the pair is), 'same' if they share an ancestor
        at every standard rank they both define, or None if either taxid is
        unknown. A coarser rank means a more distant pair (e.g. 'superkingdom' =
        cross-kingdom; 'genus' = two genera in one family).
        """
        if taxid_a not in self.parent or taxid_b not in self.parent:
            return None
        if taxid_a == taxid_b:
            return 'same'
        # Walk coarse -> fine and return the first (coarsest) rank where the two
        # ancestors differ. Two genera in one family share a family but differ at
        # genus -> 'genus'; a bacterium vs a eukaryote differ at the top -> the
        # coarsest rank, 'superkingdom'.
        compared_any = False
        for rk in reversed(STANDARD_RANKS):
            anc_a = self.rank_ancestor(taxid_a, rk)
            anc_b = self.rank_ancestor(taxid_b, rk)
            if anc_a is None or anc_b is None:
                continue
            compared_any = True
            if anc_a != anc_b:
                return rk
        # no standard rank was comparable (unclassified/environmental taxa): report
        # unknown (None) so callers fall open to the positional comparison --
        # returning 'same' here would silently call such an insertion native
        return 'same' if compared_any else None


def rank_at_least_as_coarse(rank, threshold):
    """True if rank is the same or coarser than threshold in STANDARD_RANKS.

    Used to decide a foreign call: with threshold 'family', a divergence at
    'family' or coarser (order/class/.../superkingdom) counts as foreign.
    """
    if rank in (None, 'same'):
        return False
    try:
        return STANDARD_RANKS.index(rank) >= STANDARD_RANKS.index(threshold)
    except ValueError:
        return False
