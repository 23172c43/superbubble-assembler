# Superbubble Assembler

Bộ lắp ráp hệ gen dựa trên **đồ thị de Bruijn (de Bruijn Graph)** cài đặt bằng Python thuần (standard library Python 3.12+), hỗ trợ:
- Đếm k-mer từ `FASTA`/`FASTQ` (kể cả `.gz`) hoặc đọc bảng đếm từ **KMC** / **Jellyfish**.
- Dựng đồ thị de Bruijn, nén đường không phân nhánh thành **UnitigGraph**, và tách ngược unitig về k-mer để tái nén.
- Đơn giản hóa đồ thị theo 4 chế độ (**Mode A**, **Mode B**, **Mode C**, **Mode D**): cắt nhánh cụt (`REMOVE-TIPS`), gộp bong bóng đơn (`SIMPLE-BUBBLES`), `TOUR-BUS-LITE`, giải quyết tham lam **Superbubble** (`FIND-EXIT`, `SUPER-BUBBLES`, `RESOLVE`), và giải đồng thời **chuỗi siêu bọt khí bằng tối ưu toàn cục MILP** (`Mode D`).
- Kiểm chứng thuật toán superbubble bằng bộ vét cạn chuẩn vàng (`BRUTE-SUPERBUBBLES`) trên đồ thị ngẫu nhiên và bộ benchmark 3 kịch bản (`diploid`, `repeats`, `metagenome`).

---

## 1. Cấu trúc thư mục

```text
superbubble-assembler/
├── README.md
├── assembler/                  # Lõi bộ lắp ráp
│   ├── __init__.py             # Export API công khai của gói assembler
│   ├── kmers.py                # COUNT-KMERS, đọc bảng KMC / Jellyfish
│   ├── graph.py                # BUILD-GRAPH, COMPACT-UNITIGS, tách lại k-mer
│   ├── tips.py                 # REMOVE-TIPS
│   ├── bubbles.py              # SIMPLE-BUBBLES, TOUR-BUS-LITE
│   ├── superbubble.py          # FIND-EXIT, SUPER-BUBBLES, RESOLVE
│   ├── milp_resolve.py         # Mode D: Superbubble-Guided Global MILP
│   ├── simplify.py             # SIMPLIFY (A/B/C/D), xuất FASTA
│   └── cli.py                  # Điểm vào dòng lệnh (python3 -m assembler.cli)
├── tests/                      # Bộ kiểm thử unittest
│   ├── test_brute.py           # BRUTE-SUPERBUBBLES & kiểm tra ngẫu nhiên
│   └── test_units.py           # Unit test cho từng module & CLI
└── bench/                      # Bộ giả lập, đánh giá & vẽ biểu đồ
    ├── simulate.py             # Sinh hap1, hap2, truth_variants.tsv, reads.fq
    ├── evaluate.py             # Tính N50, đối chiếu minimap2/fallback & biến thể
    ├── plots.py                # Vẽ biểu đồ SVG (+ PNG nếu có matplotlib)
    ├── run_all.sh              # Chạy toàn bộ benchmark từ đầu đến cuối
    └── out/                    # Kết quả sinh ra khi chạy bench/run_all.sh
```

---

## 2. Kiến trúc liên kết giữa các module

### Luồng lắp ráp chính (`python3 -m assembler.cli`)

```text
reads.fq / KMC / Jellyfish
        │
        ▼
 [assembler/kmers.py]
   count_kmers() / load_kmer_table()
        │  dict[kmer -> count]
        ▼
 [assembler/graph.py]
   build_graph() -> DeBruijnGraph -> compact_unitigs() -> UnitigGraph
        │
        ▼
 [assembler/simplify.py]  simplify_graph(ug, mode="A"|"B"|"C"|"D")
   ├──► [assembler/tips.py]         remove_tips(ug)                   [Mode A, B, C, D]
   ├──► [assembler/bubbles.py]      simple_bubbles(), tour_bus_lite() [Mode B, C]
   ├──► [assembler/superbubble.py]  resolve_superbubbles()            [Mode C]
   ├──► [assembler/milp_resolve.py] resolve_superbubble_chains_milp() [Mode D]
   └──► [assembler/graph.py]        recompact(ug) [A/B/C] | compact_linear_unitigs(ug) [D]
        │
        ▼
 [assembler/simplify.py]  export_fasta(ug, output_path)
        │
        ▼
     ctg.fa
```

### Luồng kiểm thử & benchmark

```text
[tests/test_brute.py]  ──đối chiếu chéo──► [assembler/superbubble.py]
[tests/test_units.py]  ──kiểm thử API────► toàn bộ module trong assembler/

[bench/run_all.sh]
   ├── 1. [bench/simulate.py]  ──► hap1.fa, hap2.fa, truth_variants.tsv, reads.fq
   ├── 2. [assembler/cli.py]   ──(Mode A, B, C trên reads.fq)──► ctg_A.fa, ctg_B.fa, ctg_C.fa
   ├── 3. [bench/evaluate.py]  ──(đối chiếu ctg_*.fa với hap1/hap2/truth)──► metrics.tsv
   └── 4. [bench/plots.py]     ──(đọc metrics.tsv)──► benchmark_comparison.svg
```

---

## 3. Chi tiết từng file, lớp, hàm & thuật toán

### 3.1. `assembler/__init__.py`
Re-export toàn bộ các lớp và hàm công khai (`__all__`) từ `kmers`, `graph`, `tips`, `bubbles`, `superbubble`, `simplify` để có thể import trực tiếp từ `assembler`.

---

### 3.2. `assembler/kmers.py`
**Hằng số nội bộ:** `_COMPLEMENT` (bảng chuyển đổi `ACGTacgtNn <-> TGCAtgcaNn`), `_VALID_BASES = frozenset("ACGT")`.

**Các hàm:**
- `revcomp(seq: str) -> str`: Trả về chuỗi đảo ngược bổ sung (reverse complement).
- `canonical_kmer(kmer: str) -> str`: Trả về `min(kmer, revcomp(kmer))`.
- `_open_text(path)`: Mở file văn bản thường hoặc `.gz` qua `gzip.open`.
- `iter_reads(path) -> Iterator[tuple[str, str]]`: Tự nhận diện định dạng FASTQ (`@`) hoặc FASTA (`>`, hỗ trợ nhiều dòng), trả về từng cặp `(read_name, seq_upper)`.
- `count_kmers(reads_path, k, min_count=1, canonical=False) -> dict[str, int]` (`COUNT-KMERS`): Đếm mọi k-mer hợp lệ (`A/C/G/T`) trong file đọc.
- `_parse_columnar_table(path, min_count=1) -> tuple[dict[str, int], int]`: Đọc bảng dạng `<kmer>\t<count>` hoặc `<kmer> <count>`, kiểm tra đồng nhất độ dài `k`.
- `read_kmc_table(path, min_count=1)` & `read_jellyfish_table(path, min_count=1)` & `load_kmer_table(path, fmt="auto", min_count=1)`: Đọc bảng dump từ KMC (cột) hoặc Jellyfish (tự phân biệt dạng cột `-c` và dạng FASTA `>count\n<kmer>`).

**Mã giả:**
```text
FUNCTION COUNT-KMERS(reads_path, k, min_count=1, canonical=False):
    counts = Counter()
    FOR (name, seq) in ITER-READS(reads_path):
        FOR i = 0 .. len(seq) - k:
            km = seq[i : i + k]
            IF set(km) <= {A, C, G, T}:
                IF canonical: km = min(km, REVCOMP(km))
                counts[km] += 1
    RETURN {km: c FOR km, c in counts IF c >= min_count}
```

---

### 3.3. `assembler/graph.py`
**Các lớp & thành phần:**
1. **`DeBruijnGraph(k: int)`**: Đồ thị có hướng với đỉnh là `(k-1)`-mer và cạnh là `k`-mer.
   - Thuộc tính: `k`, `out_edges: dict[str, dict[str, int]]`, `in_edges: dict[str, dict[str, int]]`, `nodes: set[str]`.
   - Phương thức:
     - `add_kmer(kmer, count=1)`: Thêm cạnh `kmer[:-1] -> kmer[1:]` với trọng số giữ `max(prev, count)`.
     - `indeg(node)`, `outdeg(node)`: Bậc vào / bậc ra.
     - `is_linear(node) -> bool`: Trả về `True` khi `indeg(node) == 1 and outdeg(node) == 1`.
2. **`Unitig` (`@dataclass`)**: Biểu diễn một đường không phân nhánh đã nén.
   - Thuộc tính: `uid: int`, `seq: str`, `k: int`, `kmer_counts: list[int]`.
   - `@property`: `length` (`len(seq)`), `num_kmers` (`len(seq) - k + 1`), `cov` (trung bình `kmer_counts`), `total_weight` (`sum(kmer_counts)`), `start_k1` (`seq[:k-1]`), `end_k1` (`seq[-(k-1):]`).
3. **`UnitigGraph(k: int)`**: Đồ thị có hướng mà mỗi đỉnh là một `Unitig`, cạnh nối hai unitig trùng `(k-1)`-mer tiếp giáp.
   - Thuộc tính: `k`, `unitigs: dict[int, Unitig]`, `out_edges: dict[int, set[int]]`, `in_edges: dict[int, set[int]]`, `_next_uid`.
   - Phương thức: `nodes()`, `add_unitig(seq, kmer_counts)`, `add_edge(u, v)`, `remove_edge(u, v)`, `remove_unitig(uid)`, `indeg(uid)`, `outdeg(uid)`, `succs(uid)`, `preds(uid)`, `path_sequence(path)` (nối chuỗi bỏ phần trùng `k-1` base), `path_kmer_counts(path)`, `to_kmers()`.

**Các hàm:**
- `build_graph(kmer_counts, k, double_stranded=False) -> DeBruijnGraph` (`BUILD-GRAPH`)
- `compact_unitigs(dbg) -> UnitigGraph` (`COMPACT-UNITIGS`)
- `unitigs_to_kmers(ug) -> dict[str, int]` (tách unitig lại thành k-mer)
- `recompact(ug) -> UnitigGraph` (tách k-mer $\rightarrow$ dựng DBG $\rightarrow$ nén lại unitig)

**Mã giả:**
```text
FUNCTION BUILD-GRAPH(kmer_counts, k, double_stranded=False):
    dbg = DeBruijnGraph(k)
    FOR (km, cnt) in kmer_counts với cnt > 0:
        dbg.add_kmer(km, cnt)
        IF double_stranded AND REVCOMP(km) != km:
            dbg.add_kmer(REVCOMP(km), cnt)
    RETURN dbg

FUNCTION COMPACT-UNITIGS(dbg):
    ug = UnitigGraph(dbg.k); visited_edges = set()
    // Pha 1: đường xuất phát từ mọi nút không tuyến tính
    FOR u in sorted(dbg.nodes) IF NOT dbg.is_linear(u):
        FOR v in sorted(dbg.out_edges[u]) với (u + v[-1]) chưa thăm:
            đánh dấu cạnh đã thăm; đi tiếp qua các đỉnh is_linear(curr)
            tạo Unitig từ chuỗi ký tự và mảng counts thu được
    // Pha 2: chu trình thuần cô lập (mọi đỉnh trên vòng đều 1-in-1-out)
    FOR (u, v) chưa thăm:
        đi hết vòng đến khi quay về u -> tạo Unitig
    // Nối cạnh trên UnitigGraph: u -> v nếu u.end_k1 == v.start_k1
    RETURN ug

FUNCTION UNITIGS-TO-KMERS(ug):
    kmers = {}
    FOR ut in ug.unitigs.values():
        FOR i = 0 .. len(ut.seq) - ug.k:
            km = ut.seq[i : i + ug.k]
            kmers[km] = max(kmers.get(km, 0), ut.kmer_counts[i])
    RETURN kmers
```

---

### 3.4. `assembler/tips.py`
**Các hàm:**
- `_is_better_sibling(candidate_cov, candidate_len, tip_cov, tip_len) -> bool`: Trả về `True` nếu nhánh anh em dài hơn với `cov >= 0.5 * tip_cov`, hoặc có `cov > tip_cov`, hoặc dài bằng/hơn và `cov >= tip_cov`.
- `remove_tips(ug, max_tip_len=None, max_tip_cov=None, min_isolated_cov=1.5, max_iters=20) -> int` (`REMOVE-TIPS`): Mặc định `max_tip_len = 2 * ug.k`.

**Mã giả:**
```text
FUNCTION REMOVE-TIPS(ug, max_tip_len=2*k, max_tip_cov=None, min_isolated_cov=1.5, max_iters=20):
    FOR iter = 1 .. max_iters:
        to_remove = set()
        FOR (uid, ut) in ug.unitigs IF ut.length <= max_tip_len:
            IF indeg(uid) == 0 AND outdeg(uid) == 0:
                IF ut.cov <= min_isolated_cov: to_remove.add(uid)
            ELSE IF outdeg(uid) == 0 AND indeg(uid) >= 1:         // out-tip
                IF (max_tip_cov is None OR ut.cov <= max_tip_cov):
                    IF có cha p chứa anh em sib mạnh hơn ut: to_remove.add(uid)
            ELSE IF indeg(uid) == 0 AND outdeg(uid) >= 1:         // in-tip
                IF (max_tip_cov is None OR ut.cov <= max_tip_cov):
                    IF có con s chứa anh em sib mạnh hơn ut: to_remove.add(uid)
        IF to_remove rỗng: BREAK
        FOR uid in to_remove: ug.remove_unitig(uid)
```

---

### 3.5. `assembler/bubbles.py`
**Các hàm:**
- `_levenshtein(a, b) -> int`: Cắt tiền tố chung và hậu tố chung trước rồi chạy DP Levenshtein trên phần lõi còn lại.
- `sequence_identity(a, b, min_identity=0.0) -> float`: Cắt tỉa nhanh nếu chênh lệch độ dài vượt `1 - min_identity`, sau đó trả về `1.0 - dist / max(len(a), len(b))`.
- `_transfer_coverage(ug, winner_uids, loser_uids)`: Cộng phần `round(sum(cov(loser)))` vào `kmer_counts` của `winner_uids`.
- `simple_bubbles(ug, max_len=None, min_identity=0.7) -> int` (`SIMPLE-BUBBLES`, mặc định `max_len = 4 * k`).
- `_reconstruct_path(parent, node) -> list[int]` & `_path_support(ug, path) -> tuple[float, int]` (`(min_cov, total_weight)`).
- `tour_bus_lite(ug, max_len=None, min_identity=0.78, max_visited=64) -> int` (`TOUR-BUS-LITE`, mặc định `max_len = 6 * k`).

**Mã giả:**
```text
FUNCTION SIMPLE-BUBBLES(ug, max_len=4*k, min_identity=0.7):
    WHILE True:
        groups = gom mọi unitig uid có (indeg==1, outdeg==1, len <= max_len) theo (pred s, succ t) với s != t
        FOR (s, t), branches in groups với len(branches) >= 2:
            sắp branches giảm dần theo (cov, length, -uid); winner = branches[0]
            to_drop = [b in branches[1:] nếu sequence_identity(winner, b) >= min_identity]
            _transfer_coverage(ug, [winner], to_drop)
            xóa mọi b in to_drop
        IF không có nhóm nào bị xóa: BREAK

FUNCTION TOUR-BUS-LITE(ug, max_len=6*k, min_identity=0.78, max_visited=64):
    WHILE True:
        collapsed_in_pass = 0
        FOR s in sorted(unitigs) với outdeg(s) >= 2:
            chạy Dijkstra (min-heap theo khoảng cách tích lũy step_len = len(v) - (k - 1))
            dừng khi visited >= max_visited hoặc nd > max_len
            KHI gặp đỉnh kề v đã có trong dist:
                p1 = đường đã lưu tới v; p2 = đường qua u -> v
                cắt tiền tố chung tới LCA -> sub1, sub2 (đảm bảo nút nội tại rời nhau)
                IF sequence_identity(path_sequence(sub1), path_sequence(sub2)) >= min_identity:
                    chọn win_sub, lose_sub theo _path_support(nút nội tại)
                    IF lose_inner không rỗng:
                        chỉ xóa nếu mọi preds/succs của lose_inner nằm trọn trong set(lose_sub)
                        _transfer_coverage và xóa lose_inner khỏi ug
                    ELSE:
                        ug.remove_edge(lose_sub[0], lose_sub[1])  // cạnh tắt trực tiếp
                    collapsed_in_pass += 1; BREAK sang nút s kế tiếp
        IF collapsed_in_pass == 0: BREAK
```

---

### 3.6. `assembler/superbubble.py`
**Lớp & cấu trúc dữ liệu:**
- **`Superbubble` (`@dataclass(frozen=True)`)**: `entrance: int`, `exit: int`, `interior: frozenset[int]`, `nodes: frozenset[int]`.

**Các hàm:**
- `_extract_adj(graph)`: Chuẩn hóa cả `UnitigGraph` lẫn `dict` kề thành `(adj, radj, sorted_nodes)`.
- `find_exit(adj, radj, s) -> tuple[int, frozenset[int]] | None` (`FIND-EXIT`): Thuật toán Onodera et al. (2013).
- `find_superbubbles(graph, include_trivial=False) -> list[Superbubble]` (`SUPER-BUBBLES`).
- `_best_dag_path(ug, sb) -> list[int] | None`: Topological sort (Kahn) + quy hoạch động trên `G[sb.nodes]`.
- `resolve_superbubble(ug, sb) -> bool` (`RESOLVE`): Giữ `best_path`, cộng độ phủ nút bị loại, xóa cạnh tắt dư thừa và xóa nút nội tại thừa.
- `resolve_superbubbles(ug, max_nodes=128, max_iters=200) -> int`: Giải quyết lặp từ superbubble nhỏ nhất (lồng bên trong) ra ngoài.

**Mã giả:**
```text
FUNCTION FIND-EXIT(adj, radj, s):
    IF adj[s] rỗng: RETURN None
    queue = deque([s]); visited = set(); waiting = set(); seen_in = {}
    WHILE queue không rỗng:
        u = queue.popleft()
        IF u in visited: RETURN None
        visited.add(u)
        IF adj[u] rỗng: RETURN None                               // ngõ cụt
        FOR v in adj[u]:
            IF v == s OR v in visited: RETURN None                // chu trình
            seen_in[v] += 1
            IF seen_in[v] == len(radj[v]):
                waiting.discard(v); queue.append(v)
            ELSE:
                waiting.add(v)
        IF len(queue) == 1 AND waiting rỗng:
            t = queue[0]
            IF t in adj[t] OR tồn tại w in adj[t] nằm trong visited:
                RETURN None                                       // cạnh ngược phá DAG
            RETURN (t, visited | {t})
    RETURN None

FUNCTION RESOLVE(ug, sb):
    topo = Kahn_toposort(G[sb.nodes])
    best_score[s] = (inf, 0, 0)
    FOR u in topo:
        FOR v in sub_adj[u]:
            // Nếu v == exit: giữ nguyên (b_cov, tot_w, neg_len - 1)
            // Nếu v nội tại: (min(b_cov, v.cov), tot_w + v.total_weight, neg_len - 1)
            cập nhật best_score[v] và parent[v] nếu cand > best_score[v]
    best_path = truy vết từ exit về entrance
    cộng cov các nút nội tại bị loại vào các nút nội tại trên best_path
    xóa các cạnh giữa nút thuộc best_path nhưng không nằm liên tiếp trên best_path
    xóa mọi nút trong sb.interior không thuộc best_path
```

---

### 3.7. `assembler/milp_resolve.py` (Mode D — Superbubble-Guided Global MILP)
**Lớp & cấu trúc dữ liệu:**
- **`SuperbubbleChain` (`@dataclass(frozen=True)`)**: `entrance: int`, `exit: int`, `nodes: frozenset[int]`, `edges: tuple[tuple[int, int], ...]`.
- **`MILPSolution` (`@dataclass`)**: `node_copies: dict[int, int]`, `edge_flows: dict[tuple[int, int], int]`, `objective: float`, `backend: str` (`"scipy_highs"`, `"pulp_cbc"`, hoặc `"exact_bnb"`).

**Các hàm chính:**
- `estimate_baseline_coverage(ug, min_len_factor=5) -> float`: Loại bỏ unitig nhiễu (`cov <= 2.0`), lọc các unitig dài (`length >= 5 * k` hoặc top 25%), cắt ngoại lai 10% hai đầu, tính trung vị có trọng số chiều dài, và tự phát hiện chữ ký lưỡng bội/1:1 qua các cặp nhánh bong bóng để trả về độ phủ nền đơn bản $C_0$.
- `group_into_chains(ug, sbs=None, max_nodes=128) -> list[SuperbubbleChain]`: Loại bỏ siêu bọt khí bị bao trọn bên trong bọt khí lớn hơn, rồi nối tiếp các siêu bọt khí có `t1 == s2` hoặc nối qua cầu tuyến tính duy nhất thành chuỗi $G_C = (V_C, E_C)$ có kích thước $\le$ `max_nodes`.
- `solve_chain_milp(ug, chain, c0, lambda_pen=0.1, backend="auto") -> MILPSolution | None`: Giải MILP trên $G_C$ (tự chọn `scipy.optimize.milp`/HiGHS, `pulp`/CBC, hoặc bộ giải nhánh-cận topo chính xác `_solve_exact_bnb` bằng Python thuần).
- `_untangle_separated_junctions(ug, chain, sol, c0) -> bool`: Tách nút cổ chai đa bản sao bên trong chuỗi khi độ phủ hai nhánh vào/ra phân tách rõ (`>= 0.35 * C_0` và tỷ lệ `>= 1.4x`) và lưu lượng khớp đôi; giữ nguyên nút giao khi độ phủ ngang bằng nhau để đảm bảo không gây switch error.
- `resolve_superbubble_chains_milp(ug, lambda_pen=0.1, max_chain_nodes=128, baseline_cov=None, backend="auto") -> int`: Điều phối toàn bộ Mode D (gồm `_prune_obvious_error_branches`, giải MILP theo chuỗi, cắt `x_u == 0` và `f_uv == 0`, tách luồng).

**Mô hình MILP trên từng chuỗi $G_C = (V_C, E_C)$:**
$$\min \sum_{u \in V_C} L_u d_u + \lambda \sum_{(u,v) \in E_C} f_{uv}$$
với bảo toàn luồng $\sum f_{pu} = x_u = \sum f_{uv}$ tại mọi nút trong, $x_S = x_T \ge 1$, và tuyến tính hóa $d_u \ge \pm (x_u C_0 - c_u)$.

---

### 3.8. `assembler/simplify.py` & `assembler/cli.py`
**Lớp & hàm trong `simplify.py`:**
- **`SimplifyStats` (`@dataclass`)**: `mode`, `rounds`, `tips_removed`, `simple_bubbles_popped`, `tour_bus_collapsed`, `superbubbles_resolved`, `milp_chains_resolved`, cùng phương thức `to_dict()`.
- `simplify_graph(ug, mode="C", max_rounds=5, max_tip_len=None, max_bubble_len=None, min_identity=0.75, max_superbubble_nodes=128, milp_lambda=0.1, milp_baseline_cov=None) -> tuple[UnitigGraph, SimplifyStats]` (`SIMPLIFY`).
- `export_fasta(ug, output_path, min_len=0, dedup_rc=True, prefix="ctg", line_width=80) -> list[tuple[str, str, float]]`.

**Hàm trong `cli.py`:**
- `compute_n50(lengths) -> int`: Tính N50 bằng cách sắp xếp giảm dần và cộng dồn đến $\ge 50\%$ tổng chiều dài.
- `build_parser() -> argparse.ArgumentParser`: Định nghĩa các cờ `--mode {A,B,C,D}`, `--k`, `--min-count`, `--format {auto,reads,kmc,jellyfish}`, `--single-strand`, `--min-contig-len`, `--max-rounds`, `--stats-json`, `-o/--output`.
- `_detect_input_kind(path, fmt)` & `main(argv=None) -> int`: Thực thi luồng hoàn chỉnh, đo `runtime_sec` và in thống kê ra `stderr`.

**Mã giả:**
```text
FUNCTION SIMPLIFY(ug, mode="C", max_rounds=5):
    stats = SimplifyStats(mode)
    FOR rnd = 1 .. max_rounds:
        changed = remove_tips(ug)
        IF mode in {"B", "C"}:
            changed += simple_bubbles(ug) + tour_bus_lite(ug)
        IF mode == "C":
            changed += resolve_superbubbles(ug)
        IF mode == "D":
            changed += resolve_superbubble_chains_milp(ug)
            ug = compact_linear_unitigs(ug)
        ELSE:
            ug = recompact(ug)
        IF changed == 0: BREAK
    RETURN ug, stats
```

---

### 3.9. `tests/test_brute.py` & `tests/test_units.py`
**Trong `tests/test_brute.py`:**
- `_forward_without_exit(adj, s, t)`: BFS xuôi từ `s`, không mở rộng ra khỏi `t`.
- `_backward_without_entrance(radj, t, s)`: BFS ngược từ `t`, không mở rộng qua `s`.
- `_is_induced_dag(adj, nodes)`: Kiểm tra phi chu trình bằng thuật toán Kahn.
- `brute_superbubbles(graph, include_trivial=False)` (`BRUTE-SUPERBUBBLES`): Tìm mọi cặp `(s, t)` thỏa mãn đủ 4 điều kiện Reachability, Matching, Acyclicity, Minimality.
- **`TestBruteSuperbubbles(unittest.TestCase)`**:
  - `test_handcrafted_edge_cases`: 10 đồ thị biên.
  - `test_random_directed_graphs`: 250 đồ thị có hướng ngẫu nhiên (`N = 4..15`).
  - `test_random_dags_with_planted_superbubbles`: 150 DAG ngẫu nhiên (`N = 6..18`).

**Trong `tests/test_units.py`:**
- **`TestKmers`**: `test_revcomp_and_count_kmers_fastq_and_gz`, `test_kmc_and_jellyfish_tables`.
- **`TestGraphAndCompaction`**: `test_build_compact_and_unitigs_to_kmers_roundtrip`, `test_pure_isolated_cycle_preserved`.
- **`TestSimplificationPasses`**: `test_remove_tips`, `test_simple_bubbles_and_tour_bus_lite`, `test_resolve_nested_superbubble`.
- **`TestSimplifyAndCLI`**: `test_cli_end_to_end_modes` (kiểm thử đầu-cuối CLI cho cả `mode=C` và `mode=D`).
- **`TestModeDMILP`**: `test_milp_section5_three_branch_bubble` (kiểm tra ví dụ 3 nhánh có nhiễu 2x), `test_milp_avoids_switch_error_and_untangles_unequal_strains` (kiểm tra chống switch error lưỡng bội 22/18 vs 18/22 và tách nút lặp 30x vs 15x).

---

### 3.10. Thư mục `bench/`
1. **`bench/simulate.py`**:
   - Hỗ trợ `--scenario {diploid,repeats,metagenome}`: `generate_repeat_genome` (lặp nối tiếp và lặp xen kẽ 2–3 bản sao), `generate_diploid_haplotypes` (`hap1`, `hap2` với `SNP`, `INS`, `DEL`, `COMPLEX`), `generate_metagenome` (hỗn hợp chủng gần họ tỷ lệ phủ lệch).
   - Tạo `hap1.fa`, `hap2.fa`, `truth_variants.tsv`, và `reads.fq`.
2. **`bench/evaluate.py`**:
   - `compute_contiguity` (`N50`, `NG50`, `N90`, `L50`, `auN`, `max_len`), `evaluate_alignment` (`minimap2` hoặc `python_fallback` tính `genome_fraction` và `split_misassemblies`), `evaluate_variants` (`variant_recall`, `both_alleles_recall`, `switch_errors`, `chimeric_contigs`), ghép thêm `runtime_sec` và `milp_chains_resolved` từ `--stats-json`.
3. **`bench/plots.py`**:
   - Vẽ 4 khung SVG (+ PNG nếu có `matplotlib`): `N50`, `Genome Fraction`, `Both-Alleles Recall`, `Switch Errors`.
4. **`bench/run_all.sh`**:
   - Chạy lần lượt 3 kịch bản (`diploid`, `repeats`, `metagenome`) $\times$ 4 chế độ (`A`, `B`, `C`, `D`) $\rightarrow$ `evaluate` $\rightarrow$ `plots` $\rightarrow$ in bảng tổng hợp `metrics.tsv`.

---

## 4. Hướng dẫn chạy nhanh

```bash
# 1. Chạy toàn bộ unit test và kiểm chứng brute-force superbubbles
python3 -m unittest discover -s tests -v

# 2. Chạy lắp ráp trực tiếp bằng CLI (ví dụ Mode C hoặc Mode D, k=31)
python3 -m assembler.cli --mode C --k 31 reads.fq -o ctg_c.fa
python3 -m assembler.cli --mode D --k 31 reads.fq -o ctg_d.fa

# 3. Chạy lắp ráp từ bảng k-mer của KMC hoặc Jellyfish
python3 -m assembler.cli --mode D --format kmc kmc_dump.txt -o ctg.fa
python3 -m assembler.cli --mode D --format jellyfish jf_dump.fa -o ctg.fa

# 4. Chạy toàn bộ benchmark 3 kịch bản (Mode A, B, C, D + đánh giá + vẽ biểu đồ)
bash bench/run_all.sh
```
