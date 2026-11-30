"""Tip removal on compacted unitig graphs."""

from __future__ import annotations

from assembler.graph import UnitigGraph


def _is_better_sibling(candidate_cov: float, candidate_len: int, tip_cov: float, tip_len: int) -> bool:
    """Return True if a sibling branch has stronger or longer support than the tip."""
    if candidate_len > tip_len and candidate_cov >= tip_cov * 0.5:
        return True
    if candidate_cov > tip_cov:
        return True
    return candidate_len >= tip_len and candidate_cov >= tip_cov


def remove_tips(
    ug: UnitigGraph,
    max_tip_len: int | None = None,
    max_tip_cov: float | None = None,
    min_isolated_cov: float = 1.5,
    max_iters: int = 20,
) -> int:
    """REMOVE-TIPS: Iteratively prune short dead-end out-tips and in-tips."""
    if max_tip_len is None:
        max_tip_len = 2 * ug.k

    total_removed = 0
    for _ in range(max_iters):
        to_remove: set[int] = set()

        for uid, ut in list(ug.unitigs.items()):
            if uid in to_remove or ut.length > max_tip_len:
                continue

            indeg = ug.indeg(uid)
            outdeg = ug.outdeg(uid)

            # Case 1: Isolated short low-coverage unitig (e.g. singleton error read)
            if indeg == 0 and outdeg == 0:
                if min_isolated_cov > 0 and ut.cov <= min_isolated_cov:
                    to_remove.add(uid)
                continue

            # Case 2: Out-tip (dead end with incoming junction)
            if outdeg == 0 and indeg >= 1:
                if max_tip_cov is not None and ut.cov > max_tip_cov:
                    continue
                is_tip = False
                for p in ug.preds(uid):
                    siblings = [s for s in ug.succs(p) if s != uid and s not in to_remove]
                    if not siblings:
                        continue
                    for sib in siblings:
                        sib_ut = ug.unitigs[sib]
                        if _is_better_sibling(sib_ut.cov, sib_ut.length, ut.cov, ut.length):
                            is_tip = True
                            break
                    if is_tip:
                        break
                if is_tip:
                    to_remove.add(uid)
                continue

            # Case 3: In-tip (dead start with outgoing junction)
            if indeg == 0 and outdeg >= 1:
                if max_tip_cov is not None and ut.cov > max_tip_cov:
                    continue
                is_tip = False
                for s in ug.succs(uid):
                    siblings = [p for p in ug.preds(s) if p != uid and p not in to_remove]
                    if not siblings:
                        continue
                    for sib in siblings:
                        sib_ut = ug.unitigs[sib]
                        if _is_better_sibling(sib_ut.cov, sib_ut.length, ut.cov, ut.length):
                            is_tip = True
                            break
                    if is_tip:
                        break
                if is_tip:
                    to_remove.add(uid)

        if not to_remove:
            break
        for uid in to_remove:
            ug.remove_unitig(uid)
        total_removed += len(to_remove)

    return total_removed
