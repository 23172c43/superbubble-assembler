"""Unit tests for all superbubble-assembler modules."""

from __future__ import annotations

import gzip
import random
import tempfile
import unittest
from pathlib import Path

from assembler.bubbles import simple_bubbles, tour_bus_lite
from assembler.cli import main as cli_main
from assembler.graph import UnitigGraph, build_graph, compact_linear_unitigs, compact_unitigs, recompact, unitigs_to_kmers
from assembler.kmers import (
    count_kmers,
    iter_reads,
    load_kmer_table,
    read_jellyfish_table,
    read_kmc_table,
    revcomp,
)
from assembler.milp_resolve import (
    estimate_baseline_coverage,
    group_into_chains,
    resolve_superbubble_chains_milp,
    solve_chain_milp,
)
from assembler.simplify import export_fasta, simplify_graph
from assembler.superbubble import find_superbubbles, resolve_superbubbles
from assembler.tips import remove_tips


class TestKmers(unittest.TestCase):
    def test_revcomp_and_count_kmers_fastq_and_gz(self) -> None:
        self.assertEqual(revcomp("ACGTN"), "NACGT")
        with tempfile.TemporaryDirectory() as tmp:
            fq = Path(tmp) / "reads.fq"
            fq_gz = Path(tmp) / "reads.fq.gz"
            content = (
                "@r1\nACGTAC\n+\nIIIIII\n"
                "@r2\nGTACGT\n+\nIIIIII\n"
                "@r3\nACNTAC\n+\nIIIIII\n"
            )
            fq.write_text(content, encoding="utf-8")
            with gzip.open(fq_gz, "wt", encoding="utf-8") as fh:
                fh.write(content)

            counts_raw = count_kmers(fq, k=4, canonical=False)
            self.assertEqual(counts_raw["ACGT"], 2)
            self.assertEqual(counts_raw["CGTA"], 1)
            self.assertEqual(counts_raw["GTAC"], 2)
            # N-containing k-mers skipped
            self.assertNotIn("ACNT", counts_raw)

            counts_can = count_kmers(fq_gz, k=4, canonical=True)
            # ACGT == revcomp(ACGT); CGTA == revcomp(TACG); GTAC == revcomp(GTAC)
            self.assertEqual(counts_can["ACGT"], 2)
            self.assertEqual(counts_can["GTAC"], 2)

    def test_kmc_and_jellyfish_tables(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            kmc_path = Path(tmp) / "kmc_dump.txt"
            kmc_path.write_text("ACGT\t5\nCGTA\t2\n", encoding="utf-8")
            counts, k = read_kmc_table(kmc_path, min_count=2)
            self.assertEqual(k, 4)
            self.assertEqual(counts, {"ACGT": 5, "CGTA": 2})

            jf_col = Path(tmp) / "jf_col.txt"
            jf_col.write_text("ACGT 5\nCGTA 1\n", encoding="utf-8")
            c_col, k_col = read_jellyfish_table(jf_col, min_count=2)
            self.assertEqual(k_col, 4)
            self.assertEqual(c_col, {"ACGT": 5})

            jf_fa = Path(tmp) / "jf_dump.fa"
            jf_fa.write_text(">5\nACGT\n>3\nTGCA\n", encoding="utf-8")
            c_fa, k_fa = load_kmer_table(jf_fa, fmt="auto", min_count=1)
            self.assertEqual(k_fa, 4)
            self.assertEqual(c_fa, {"ACGT": 5, "TGCA": 3})


class TestGraphAndCompaction(unittest.TestCase):
    def test_build_compact_and_unitigs_to_kmers_roundtrip(self) -> None:
        seq = "ACGTGTGCAACGTACGT"
        k = 5
        kmers = {}
        for i in range(len(seq) - k + 1):
            km = seq[i : i + k]
            kmers[km] = kmers.get(km, 0) + 10

        dbg = build_graph(kmers, k=k)
        ug = compact_unitigs(dbg)
        self.assertGreaterEqual(len(ug.unitigs), 1)

        recovered = unitigs_to_kmers(ug)
        self.assertEqual(set(recovered.keys()), set(kmers.keys()))
        ug2 = recompact(ug)
        self.assertEqual(len(ug2.unitigs), len(ug.unitigs))

    def test_pure_isolated_cycle_preserved(self) -> None:
        # Cycle of 4-mers: ACGT -> CGTA -> GTAC -> TACG -> ACGT
        kmers = {"ACGT": 4, "CGTA": 4, "GTAC": 4, "TACG": 4}
        dbg = build_graph(kmers, k=4)
        ug = compact_unitigs(dbg)
        self.assertEqual(len(ug.unitigs), 1)
        recovered = unitigs_to_kmers(ug)
        self.assertEqual(set(recovered.keys()), set(kmers.keys()))


class TestSimplificationPasses(unittest.TestCase):
    def test_remove_tips(self) -> None:
        # Main backbone + short low-cov out-tip and in-tip
        k = 5
        main = "AAAACCCCGGGGTTTT"
        out_tip = "CCCCT"  # branches from CCCC -> CCCCT (tip!)
        in_tip = "TCCCC"   # enters CCCC from TCCCC (in-tip!)
        kmers: dict[str, int] = {}
        for i in range(len(main) - k + 1):
            kmers[main[i : i + k]] = 20
        kmers[out_tip] = 1
        kmers[in_tip] = 1

        ug = compact_unitigs(build_graph(kmers, k=k))
        removed = remove_tips(ug, max_tip_len=2 * k)
        self.assertGreaterEqual(removed, 1)
        ug = recompact(ug)
        seqs = [u.seq for u in ug.unitigs.values()]
        self.assertEqual(seqs, [main])

    def test_simple_bubbles_and_tour_bus_lite(self) -> None:
        k = 5
        # Unique 4-mers along backbone so no accidental repeat cycles
        hap1 = "AAACCCTTTGGGATCGATAG"
        hap2 = "AAACCCTTTGAGATCGATAG"  # 1 SNP (G->A) in the middle
        kmers: dict[str, int] = {}
        for i in range(len(hap1) - k + 1):
            kmers[hap1[i : i + k]] = 25
        for i in range(len(hap2) - k + 1):
            km = hap2[i : i + k]
            kmers[km] = max(kmers.get(km, 0), 10)

        ug = compact_unitigs(build_graph(kmers, k=k))
        popped = simple_bubbles(ug)
        self.assertEqual(popped, 1)
        ug = recompact(ug)
        self.assertEqual(len(ug.unitigs), 1)
        self.assertEqual(next(iter(ug.unitigs.values())).seq, hap1)

        ug2 = compact_unitigs(build_graph(kmers, k=k))
        collapsed = tour_bus_lite(ug2)
        self.assertEqual(collapsed, 1)

    def test_resolve_nested_superbubble(self) -> None:
        # Construct haplotypes with unique (k-1)-mers forming a 7-node superbubble
        k = 5
        ref  = "AGAGTTATGGAACAAGGACGCTGTCTGAGACTAGAA"
        alt1 = "AGAGTTATGGAACACGGACGCTGTCTGAGACTAGAA"
        alt2 = "AGAGTTATGGAACACGGAGGCTGTCTGAGACTAGAA"
        kmers: dict[str, int] = {}
        for seq, cov in ((ref, 30), (alt1, 10), (alt2, 5)):
            for i in range(len(seq) - k + 1):
                km = seq[i : i + k]
                kmers[km] = max(kmers.get(km, 0), cov)

        ug = compact_unitigs(build_graph(kmers, k=k))
        sbs = find_superbubbles(ug, include_trivial=False)
        self.assertGreaterEqual(len(sbs), 1)
        resolved = resolve_superbubbles(ug)
        self.assertGreaterEqual(resolved, 1)
        ug = recompact(ug)
        self.assertEqual(len(ug.unitigs), 1)
        self.assertEqual(next(iter(ug.unitigs.values())).seq, ref)


class TestSimplifyAndCLI(unittest.TestCase):
    def test_cli_end_to_end_modes(self) -> None:
        rng = random.Random(123)
        bases = "ACGT"
        hap1 = "".join(rng.choice(bases) for _ in range(400))
        # Create hap2 with clustered mutations (creating a complex superbubble for k=21)
        hap2_list = list(hap1)
        for pos in (150, 155, 250):
            hap2_list[pos] = {"A": "C", "C": "G", "G": "T", "T": "A"}[hap2_list[pos]]
        hap2 = "".join(hap2_list)

        with tempfile.TemporaryDirectory() as tmp:
            fq = Path(tmp) / "reads.fq"
            with fq.open("wt", encoding="utf-8") as fh:
                idx = 0
                for seq, copies in ((hap1, 25), (hap2, 10)):
                    for _ in range(copies):
                        for start in range(0, len(seq) - 80 + 1, 20):
                            read = seq[start : start + 80]
                            if idx % 2 == 1:
                                read = revcomp(read)
                            fh.write(f"@r{idx}\n{read}\n+\n{'I' * len(read)}\n")
                            idx += 1

            out_c = Path(tmp) / "ctg_c.fa"
            rc = cli_main(["--mode", "C", "--k", "21", str(fq), "-o", str(out_c)])
            self.assertEqual(rc, 0)
            records = list(iter_reads(out_c))
            self.assertEqual(len(records), 1)
            self.assertEqual(len(records[0][1]), len(hap1))

            out_d = Path(tmp) / "ctg_d.fa"
            rc_d = cli_main(["--mode", "D", "--k", "21", str(fq), "-o", str(out_d)])
            self.assertEqual(rc_d, 0)
            records_d = list(iter_reads(out_d))
            self.assertGreaterEqual(len(records_d), 1)


class TestModeDMILP(unittest.TestCase):
    def test_milp_section5_three_branch_bubble(self) -> None:
        # S(41x) -> {A1(21x), A2(19x), A_err(2x)} -> T(40x), C0=20x
        k = 5
        ug = UnitigGraph(k)
        s = ug.add_unitig("AAAAACCCC", [41] * 5)      # ends CCCC
        a1 = ug.add_unitig("CCCCTTTTT", [21] * 5)     # starts CCCC, ends TTTT
        a2 = ug.add_unitig("CCCCATTTT", [19] * 5)
        a_err = ug.add_unitig("CCCCGTTTT", [2] * 5)
        t = ug.add_unitig("TTTTGGGGG", [40] * 5)      # starts TTTT
        for b in (a1, a2, a_err):
            ug.add_edge(s, b)
            ug.add_edge(b, t)

        chains = group_into_chains(ug)
        self.assertEqual(len(chains), 1)
        sol = solve_chain_milp(ug, chains[0], c0=20.0, lambda_pen=1.0, backend="exact_bnb")
        self.assertIsNotNone(sol)
        assert sol is not None
        self.assertEqual(sol.node_copies[s], 2)
        self.assertEqual(sol.node_copies[t], 2)
        self.assertEqual(sol.node_copies[a1], 1)
        self.assertEqual(sol.node_copies[a2], 1)
        self.assertEqual(sol.node_copies[a_err], 0)

        resolved = resolve_superbubble_chains_milp(ug, baseline_cov=20.0, lambda_pen=1.0)
        self.assertEqual(resolved, 1)
        self.assertIn(a1, ug.unitigs)
        self.assertIn(a2, ug.unitigs)
        self.assertNotIn(a_err, ug.unitigs)

    def test_milp_avoids_switch_error_and_untangles_unequal_strains(self) -> None:
        # Serial chain S -> {A1, A2} -> M -> {B1, B2} -> T
        # Case 1: Equal diploid coverage with swapped fluctuations (22/18 then 18/22)
        k = 5
        ug_dip = UnitigGraph(k)
        s = ug_dip.add_unitig("AAAACCCCGGGGTTTT", [40] * 12)
        a1 = ug_dip.add_unitig("TTTTACGTCCCC", [22] * 8)
        a2 = ug_dip.add_unitig("TTTTATGACCCC", [18] * 8)
        m = ug_dip.add_unitig("CCCCGGGGAAAATTTT", [40] * 12)
        b1 = ug_dip.add_unitig("TTTTCGTAGGGG", [18] * 8)
        b2 = ug_dip.add_unitig("TTTTCATGGGGG", [22] * 8)
        t = ug_dip.add_unitig("GGGGTTTTCCCCAAAA", [40] * 12)
        for a in (a1, a2):
            ug_dip.add_edge(s, a)
            ug_dip.add_edge(a, m)
        for b in (b1, b2):
            ug_dip.add_edge(m, b)
            ug_dip.add_edge(b, t)

        chains = group_into_chains(ug_dip)
        self.assertEqual(len(chains), 1)
        self.assertEqual(chains[0].entrance, s)
        self.assertEqual(chains[0].exit, t)

        c0 = estimate_baseline_coverage(ug_dip)
        self.assertAlmostEqual(c0, 20.0, delta=3.0)
        resolve_superbubble_chains_milp(ug_dip, baseline_cov=20.0)
        ug_dip = compact_linear_unitigs(ug_dip)
        # All 4 biological alleles preserved, junction M intact (no chimeric A1->M->B2 join)
        for u_id in (a1, a2, m, b1, b2):
            self.assertIn(u_id, ug_dip.unitigs)

        # Case 2: Separated coverages (30x vs 15x -> C0=15x) should untangle M!
        ug_sep = UnitigGraph(k)
        s2 = ug_sep.add_unitig("AAAACCCCGGGGTTTT", [45] * 12)
        a_hi = ug_sep.add_unitig("TTTTACGTCCCC", [30] * 8)
        a_lo = ug_sep.add_unitig("TTTTATGACCCC", [15] * 8)
        m2 = ug_sep.add_unitig("CCCCGGGGAAAATTTT", [45] * 12)
        b_hi = ug_sep.add_unitig("TTTTCGTAGGGG", [30] * 8)
        b_lo = ug_sep.add_unitig("TTTTCATGGGGG", [15] * 8)
        t2 = ug_sep.add_unitig("GGGGTTTTCCCCAAAA", [45] * 12)
        for a in (a_hi, a_lo):
            ug_sep.add_edge(s2, a)
            ug_sep.add_edge(a, m2)
        for b in (b_hi, b_lo):
            ug_sep.add_edge(m2, b)
            ug_sep.add_edge(b, t2)

        resolve_superbubble_chains_milp(ug_sep, baseline_cov=15.0)
        ug_sep = compact_linear_unitigs(ug_sep)
        seqs = [ut.seq for ut in ug_sep.unitigs.values()]
        # Verify high-cov arm A_hi->M->B_hi and low-cov arm A_lo->M->B_lo stitched separately!
        self.assertTrue(any("ACGTCCCCGGGGAAAATTTTCGTA" in sq for sq in seqs))
        self.assertTrue(any("ATGACCCCGGGGAAAATTTTCATG" in sq for sq in seqs))


if __name__ == "__main__":
    unittest.main()
