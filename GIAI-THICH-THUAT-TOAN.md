# Giải thích thuật toán & quy trình — Superbubble Assembler

Tài liệu này giải thích **repo làm gì, từng bước, vì sao làm vậy**, kèm **ví dụ nucleotide cụ thể đã chạy thật** trên chính code trong repo.

Khác với `README.md` (bản liệt kê hàm + mã giả rất ngắn), tài liệu này:
- có ví dụ chạy tay từng bước với chuỗi DNA thật;
- giải thích **vì sao** mỗi bước tồn tại;
- ghi rõ **cạm bẫy và giới hạn** đã kiểm chứng bằng thực nghiệm.

> Mọi con số trong tài liệu đều được lấy bằng cách chạy code trong repo, không phải ước lượng.

---

## Mục lục

1. [Bài toán & mô hình tư duy](#1)
2. [Nền tảng: k-mer và đồ thị de Bruijn](#2)
3. [Luồng tổng thể](#3)
4. [`COUNT-KMERS` — đếm k-mer](#4)
5. [`BUILD-GRAPH` — dựng đồ thị](#5)
6. [`COMPACT-UNITIGS` — nén thành unitig](#6)
7. [`REMOVE-TIPS` — cắt nhánh cụt](#7)
8. [`SIMPLE-BUBBLES` — pop bong bóng đơn](#8)
9. [`TOUR-BUS-LITE` — Dijkstra bắt bong bóng xa](#9)
10. [`FIND-EXIT` — tìm đỉnh ra của superbubble](#10)
11. [`SUPER-BUBBLES` — quét toàn đồ thị](#11)
12. [`RESOLVE` — chọn đường tốt nhất](#12)
13. [`SIMPLIFY` — bộ điều phối Mode A/B/C](#13)
14. [`EXPORT-FASTA` + N50](#14)
15. [Quy trình benchmark](#15)
16. [Kết quả thật & cách đọc](#16)
17. [Cạm bẫy đã kiểm chứng](#17)
18. [Bảng độ phức tạp](#18)

---

<a id="1"></a>
## 1. Bài toán & mô hình tư duy

Bạn có hàng nghìn **reads** — mảnh DNA ngắn cắt vụn ngẫu nhiên từ hệ gen. Cần **xếp lại** thành các đoạn dài (contig).

```
reads ──► k-mer ──► đồ thị ──► gỡ rối ──► contig
```

Vì dữ liệu là **lưỡng bội** (2 bản sao nhiễm sắc thể, gọi là haplotype `hap1`/`hap2`), mỗi vị trí khác nhau giữa 2 bản sao sẽ tạo ra một **"cái bong bóng"** (bubble) trong đồ thị: hai đường song song cùng lối vào, cùng lối ra.

Toàn bộ repo là chuỗi thao tác: **dựng đồ thị → tìm bong bóng → chọn nhánh tốt hơn → xoá nhánh còn lại**.

### Năm khái niệm cốt lõi

| Khái niệm | Nghĩa dễ hiểu |
|---|---|
| **k-mer** | Một "từ" dài `k` ký tự (mặc định `k=31`). Cả bộ gen được cắt thành các từ chồng nhau. |
| **coverage (độ phủ)** | Số lần một k-mer được đọc thấy. Cao = thật; thấp = nhiễu/lỗi. Dùng để **chọn nhánh đúng**. |
| **de Bruijn graph** | Trò nối chữ: đỉnh là `(k-1)`-mer, cạnh là `k`-mer. "ACGT" nối "CGTA" vì chồng nhau "CGT". |
| **unitig** | Đoạn thẳng không phân nhánh (mỗi đỉnh chỉ 1 vào, 1 ra). Nén cả đoạn thành 1 "siêu đỉnh". |
| **superbubble** | "Cổ chai": 1 lối vào `s`, 1 lối ra `t`, ở giữa nhiều đường song song. |

---

<a id="2"></a>
## 2. Nền tảng: k-mer và đồ thị de Bruijn

### 2.1. k-mer là gì

Với `k = 4` và chuỗi `ACGTTGCA`:

```
ACGTTGCA
ACGT      ← vị trí 0
 CGTT     ← vị trí 1
  GTTG    ← vị trí 2
   TTGC   ← vị trí 3
    TGCA  ← vị trí 4
```

Có `len(seq) - k + 1 = 8 - 4 + 1 = 5` k-mer.

### 2.2. Cách dựng đồ thị

Mỗi k-mer tạo **một cạnh**: `kmer[:-1] ──► kmer[1:]`.

```
k-mer ACGT  →  đỉnh ACG ──► đỉnh CGT   (bỏ ký tự cuối, bỏ ký tự đầu)
k-mer CGTT  →  đỉnh CGT ──► đỉnh GTT
k-mer GTTG  →  đỉnh GTT ──► đỉnh TTG
k-mer TTGC  →  đỉnh TTG ──► đỉnh TGC
k-mer TGCA  →  đỉnh TGC ──► đỉnh GCA
```

Kết quả là một **đường thẳng**:

```
ACG → CGT → GTT → TTG → TGC → GCA
```

Đây chính là trực giác cốt lõi: **một chuỗi DNA liền mạch = một đường đi trong đồ thị**.

### 2.3. Vì sao gọi là "de Bruijn"?

Vì mọi cạnh đều dài đúng `k` và hai cạnh liên tiếp chồng nhau đúng `k-1` ký tự. Nhờ vậy, **mỗi đỉnh biết chính xác ký tự nào được thêm vào** khi đi qua nó → nối các đỉnh lại là dựng lại được chuỗi.

---

<a id="3"></a>
## 3. Luồng tổng thể

```
main(input, k, mode):                                  # assembler/cli.py
    kmers  = COUNT-KMERS(input, k)                     # dict: kmer -> số lần
    dbg    = BUILD-GRAPH(kmers, k)                     # đồ thị k-mer
    ug     = COMPACT-UNITIGS(dbg)                      # nén thành unitig
    ug,st  = SIMPLIFY(ug, mode)                        # gỡ rối (A/B/C)
    EXPORT-FASTA(ug, output)                           # xuất contig
```

Bốn bước. Nhưng bước `SIMPLIFY` bên trong lại là một vòng lặp nhiều tầng — đó là nơi toàn bộ "trí tuệ" của repo nằm.

### Ý tưởng then chốt: `recompact`

Mỗi vòng của `SIMPLIFY` kết thúc bằng:

```text
RECOMPACT(ug):
    kmers = UNITIGS-TO-KMERS(ug)     # "bung" mọi unitig ngược lại thành k-mer
    return COMPACT-UNITIGS(BUILD-GRAPH(kmers))    # "nén" lại từ đầu
```

**Vì sao phải bung ra rồi nén lại?** Vì sau khi xoá vài nhánh, hai đoạn từng bị nhánh đó chặn giờ có thể **nối liền** thành một đoạn dài hơn. `recompact` chính là bước "hàn" đó.

Ví dụ thật (Mode A trên dữ liệu benchmark):

```
round 1: xoá 1164 tips → còn 3604 unitig → recompact → 204 unitig
round 2: xoá 4 tips    → còn 180 unitig  → recompact → 154 unitig
round 3: không đổi gì  → dừng
```

Chú ý: **3604 → 204** chỉ sau một lần recompact. Đó là sức mạnh của việc hàn lại.

---

<a id="4"></a>
## 4. `COUNT-KMERS` — đếm k-mer

📁 `assembler/kmers.py:82`

### Mã giả

```text
COUNT-KMERS(reads_file, k, min_count=1, canonical=False):
    counts = {}
    với mỗi (name, read) trong ITER-READS(reads_file):      # FASTA/FASTQ, kể cả .gz
        nếu len(read) < k: bỏ qua
        với i = 0 .. len(read)-k:
            km = read[i : i+k]
            nếu km chỉ chứa A/C/G/T:                        # bỏ k-mer chứa N
                nếu canonical:
                    km = min(km, REVCOMP(km))
                counts[km] += 1
    trả về {km: c trong counts nếu c >= min_count}
```

### `canonical` để làm gì?

DNA có 2 mạch bổ sung. Một read có thể đến từ **mạch xuôi** hoặc **mạch ngược**. Vì ta **không biết** read đến từ mạch nào (sequencing cho ra cả hai), cách xử lý là chọn một **đại diện chung** cho cặp `(X, revcomp(X))`:

```text
canonical_kmer(km) = min(km, revcomp(km))     # so sánh theo thứ tự từ điển
```

Chỉ **một** trong hai được giữ làm "tên", nhưng **count được cộng dồn** — không mất gì.

**Ví dụ chạy thật** với `k=4`, ba reads `ACGTAC`, `GTACGT`, `ACNTAC`:

| | `ACGT` | `CGTA` | `GTAC` | `TACG` |
|---|---|---|---|---|
| Đếm thô | 2 | 1 | 2 | 1 |
| `canonical=True` | 2 | **2** | 2 | — |

Vì `revcomp("TACG") = "CGTA"`, nên `TACG` bị gộp vào `CGTA` → `CGTA` từ 1 thành 2.
K-mer `ACNT` bị **loại** vì chứa `N`.

### Ví dụ đời thường để hiểu ngay

Hãy tưởng tượng bạn đếm số người vào một cửa hàng, nhưng **mỗi người có hai cái tên** tuỳ theo họ bước vào từ cửa trước hay cửa sau.

```text
Cửa trước: ông "Nguyễn Văn A"     → sổ 1
Cửa sau  : cũng ông đó, tên "A. Nguyễn"  → sổ 2
```

**Cách đếm thô (không canonical):** mở **hai sổ riêng**.

```
Sổ 1 (tên "Nguyễn Văn A")  : 20 lần
Sổ 2 (tên "A. Nguyễn")     : 20 lần
```

Nhìn vào sổ 1, bạn kết luận "ông này đến 20 lần" — **sai**, thật ra là **40 lần**. Sự thật bị **chia đôi vào hai sổ**.

**Cách đếm canonical:** quy ước "hai tên này là **một người**", mở **một sổ**.

```
Sổ duy nhất ("A. Nguyễn")  : 40 lần    ← đúng
```

Canonical **không phải** là "xoá bớt dữ liệu". Nó là **sửa lại một sổ bị tách làm hai**.

### Chạy thật để thấy rõ

Tôi lấy một locus duy nhất trong genome, biết chắc **độ phủ thật = 40** (20 read mạch xuôi + 20 read mạch ngược):

```text
locus         : ACGTTAGGCCTAA
k-mer mạch xuôi : GTTAGGC
k-mer mạch ngược: GCCTAAC
tên canonical   : GCCTAAC     ← min(GTTAGGC, GCCTAAC) theo từ điển
```

| Cách đếm | `GTTAGGC` | `GCCTAAC` | Đọc đúng sự thật? |
|---|---|---|---|
| Thô (2 sổ) | 20 | 20 | ❌ mỗi sổ chỉ thấy một nửa |
| Canonical (1 sổ) | — | **40** | ✅ |

**Đây là điểm mấu chốt:** đếm thô không "giữ nhiều hơn" — nó **chia sự thật thành hai nửa**, và nếu thuật toán chỉ nhìn một ngăn thì **coverage bị đánh giá thấp đi một nửa**.

### Vì sao điều này quan trọng với lắp ráp

Các bước sau (`SIMPLE-BUBBLES`, `RESOLVE`) đều **so sánh coverage để chọn nhánh thắng**. Nếu coverage bị chia đôi, việc so sánh vẫn "tương đối đúng" (cả hai nhánh cùng bị chia đôi) — nhưng các **ngưỡng tuyệt đối** như `min_isolated_cov = 1.5` hay `max_tip_cov` sẽ **sai lệch**.

Chạy thật với `hap1` phủ 30×, `hap2` phủ 10× (nhánh hap1 phải thắng):

```
                ĐẾM THÔ          CANONICAL
nhánh hap1  : cov = 55-60      cov = 110-120
nhánh hap2  : cov = 10         cov = 20
```

Tỉ lệ **giữ nguyên** (6:1) ở cả hai cách — nên việc chọn nhánh vẫn đúng. Nhưng nếu code so sánh với một **ngưỡng cố định** (ví dụ "coverage phải > 1.5"), thì đếm thô sẽ khiến nhánh thật bị coi là nhiễu.

### Điều duy nhất canonical thật sự "mất"

Canonical mất **thông tin hướng**: sau khi gộp, ta không còn biết một read cụ thể đến từ mạch xuôi hay mạch ngược.

**Nhưng lắp ráp không cần thông tin đó.** Ta chỉ cần biết "đoạn DNA này có tồn tại và phủ bao nhiêu lần" — không cần biết nó được đọc từ phía nào. Đây là lý do canonical là lựa chọn mặc định của hầu hết assembler.

### ⚠️ Cạm bẫy: canonical BẮT BUỘC đi kèm `double_stranded`

Sau khi canonical gộp, mỗi cặp chỉ còn **một hướng**. Nếu dựng đồ thị **chỉ với hướng đó**, ta đã vô tình xoá một nửa số cạnh.

Chạy thật với genome ngẫu nhiên 300bp, `k=15`:

| Cấu hình | genome gốc là đường đi hợp lệ? | bản đảo bổ sung? |
|---|---|---|
| `canonical + double_stranded=True` | ✅ | ✅ |
| `canonical + double_stranded=False` | ❌ | ❌ |
| **không** canonical + `double_stranded=False` | ✅ | ✅ |

**Quy tắc bắt buộc — hai cái này phải đi cùng nhau:**

```
canonical = True   →  double_stranded = True     (thêm lại chiều đã gộp)
canonical = False  →  double_stranded = False    (giữ nguyên cả hai chiều)
```

`cli.py` làm đúng vì dùng **cùng một biến**:

```python
canonical = not args.single_strand
kmers = count_kmers(..., canonical=canonical)
dbg   = build_graph(kmers, k=k, double_stranded=canonical)   # ← cùng cờ
```

Chỉ khi gọi hàm trực tiếp trong Python mới có thể ghép sai hai cờ này.

### Trường hợp đặc biệt: k-mer tự đảo bổ sung (palindrome)

Có những k-mer mà bản đảo bổ sung của nó **chính là nó**: `ACGT`, `ATAT`, `ACGTACGT`. Khi đó "hai hướng" thực ra là **một**, không được thêm hai lần.

Code kiểm tra đúng:

```python
if double_stranded:
    rc = revcomp(km)
    if rc != km:                 # ← chỉ thêm nếu THỰC SỰ khác
        dbg.add_kmer(rc, cnt)
```

Kiểm chứng:

```
km = "ACGTACGT" (palindrome)  → 1 cạnh   ✓
km = "ACGTACGA" (không)       → 2 cạnh   ✓
```

Palindrome chỉ tồn tại khi `k` **chẵn** (vì với `k` lẻ, base ở giữa không thể bổ sung cho chính nó):

```
k=4 (chẵn): 16 palindrome / 256
k=5 (lẻ)  :  0 palindrome / 1024      ← không thể có
```

Repo mặc định **`k=31` (lẻ)** → nhánh này không bao giờ được chạm với cấu hình mặc định, nhưng vẫn cần vì người dùng có thể chọn `k` chẵn.

### Tóm tắt bằng một câu

> **Canonical không xoá dữ liệu — nó sửa lại một cuốn sổ bị tách làm hai.**
> Đếm thô mới là bên làm **mất một nửa coverage** ở mỗi ngăn.

| Câu hỏi | Trả lời |
|---|---|
| Canonical có làm mất coverage không? | **Không** — nó **cộng dồn** hai nửa lại thành đúng |
| Đếm thô có mất coverage không? | **Có** — mỗi ngăn chỉ thấy một nửa sự thật |
| Canonical mất gì? | Chỉ mất **thông tin hướng** của read (không cần cho lắp ráp) |
| Canonical có phải đi kèm `double_stranded`? | **Bắt buộc** — nếu không genome không lắp được |
| Canonical tiết kiệm gì? | Một nửa số khoá trong bảng đếm (bộ nhớ) |

---

<a id="5"></a>
## 5. `BUILD-GRAPH` — dựng đồ thị

📁 `assembler/graph.py:44`

### Mã giả

```text
BUILD-GRAPH(kmers, k, double_stranded):
    G = đồ thị rỗng
    với mỗi (km, cnt) trong kmers:
        nếu cnt <= 0: bỏ qua
        thêm cạnh: km[:-1] ──cnt──► km[1:]
        nếu double_stranded và REVCOMP(km) != km:
            thêm cạnh: REVCOMP(km)[:-1] ──cnt──► REVCOMP(km)[1:]
    trả về G
```

### `double_stranded` có tác dụng gì?

**Một câu:** nó **dựng đồ thị cho cả hai chiều** của DNA. Thiếu nó, đồ thị chỉ có một nửa và **không lắp được genome gốc**.

Một k-mer `ACGTA` (k=5) tương ứng cạnh `ACGT → CGTA`. Bản đảo bổ sung `TACGT` tương ứng cạnh `TACG → ACGT`. Nhìn vào code:

```
double_stranded=False:
   đỉnh : ['ACGT', 'CGTA']
   cạnh : {'ACGT': {'CGTA': 7}}                      ← 1 cạnh

double_stranded=True:
   đỉnh : ['ACGT', 'CGTA', 'TACG']
   cạnh : {'ACGT': {'CGTA': 7}, 'TACG': {'ACGT': 7}}  ← 2 cạnh
```

### Tác dụng #1: giúp genome gốc trở thành đường đi hợp lệ

Đây là tác dụng **sống còn**. Chạy thật với genome ngẫu nhiên 200bp, `k=9`, reads phủ đầy đủ:

| `double_stranded` | đỉnh | cạnh | unitig | genome xuôi lắp được? | revcomp lắp được? |
|---|---|---|---|---|---|
| `False` | 269 | 192 | 80 | ❌ thiếu 79 cạnh | ❌ thiếu 113 cạnh |
| **`True`** | 382 | 384 | **10** | ✅ **LẮP ĐƯỢC** | ✅ **LẮP ĐƯỢC** |

Chú ý số unitig: **80 mảnh vụn** vs **10 đoạn mạch lạc**. Không chỉ là "có/không lắp được" — mà là lắp **tốt hay tệ**.

### Tác dụng #2: cho cả hai chiều contig (để sau đó dedup)

Với genome không lặp 120bp, `k=10`:

```
double_stranded=False  →  44 unitig ngắn, KHÔNG có genome, KHÔNG có revcomp

double_stranded=True   →   2 unitig:
    120 bp  CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAG...
    120 bp  CCTTTACCCACTGATCATCCCACGACTAAAAGCCCTGCCAGTTTTCTGCCATTTAACTGATCTAA...
    
    genome gốc có?  True
    revcomp có?     True      ← cả hai chiều!
```

Vì đồ thị có cả hai chiều, mỗi contig thật xuất hiện **hai lần** (xuôi + ngược). Đó là lý do `EXPORT-FASTA` có tham số `dedup_rc`:

```
ug có 2 unitig (xuôi + ngược)
   export dedup_rc=False → 2 contig ra file
   export dedup_rc=True  → 1 contig ra file     ← loại bản trùng
```

**Không có `double_stranded` thì không có bản thứ hai để loại — nhưng cũng không có bản nào đúng.**

### Tác dụng #3: đồ thị gọn hơn nhiều

```
genome 200bp, k=9:
   double_stranded=False : 269 đỉnh, 192 cạnh, 80 unitig
   double_stranded=True  : 382 đỉnh, 384 cạnh, 10 unitig
```

Đỉnh và cạnh **nhiều hơn** (gần gấp đôi, đúng như dự đoán), nhưng **unitig ít hơn 8 lần**. Nghĩa là đoạn thẳng dài hơn, mạch lạc hơn. Đây là nghịch lý thú vị: thêm dữ liệu vào đồ thị lại làm **kết quả gọn hơn**.

### Vì sao lại như vậy — giải thích trực giác

Hãy tưởng tượng bạn có một **sợi dây có hai đầu**. Nếu chỉ dựng đồ thị theo **một chiều**, bạn chỉ đi được từ đầu A đến đầu B. Nhưng reads đến từ **cả hai hướng**, nên:

- Read xuôi đi theo chiều `A → B`
- Read ngược (đảo bổ sung) đi theo chiều `B → A`

Nếu đồ thị chỉ có `A → B`, các read ngược **không có đường để đi** → chúng tạo thành các mảnh rời rạc. Đó chính là "80 mảnh vụn".

`double_stranded=True` thêm **chiều ngược** `B → A` → mọi read đều có đường đi → đồ thị liền mạch.

### Chi tiết: vì sao `revcomp(km) != km` lại quan trọng

Nếu k-mer là **palindrome** (tự đảo bổ sung), thì `km == revcomp(km)`, và việc thêm cạnh thứ hai sẽ **thêm trùng**. Code kiểm tra để tránh:

```python
if rc != km:          # chỉ thêm nếu THỰC SỰ là hướng khác
    dbg.add_kmer(rc, cnt)
```

Chi tiết này đã giải thích ở mục 4. Với `k=31` (mặc định, lẻ), điều kiện này **luôn đúng** (không có palindrome với `k` lẻ), nên luôn thêm đủ hai chiều.

### Bảng tóm tắt

| `double_stranded` | Số cạnh | Genome lắp được? | Contig | Dùng khi nào |
|---|---|---|---|---|
| `False` | 1 chiều | ❌ (nếu đếm canonical) | Nhiều mảnh vụn | Chỉ khi đếm **thô** (`canonical=False`) |
| `True` | 2 chiều | ✅ | Ít, dài | Khi đếm **canonical** (mặc định) |

**Quy tắc vàng:**

```
double_stranded = canonical
```

Hai cái **phải bằng nhau**. `cli.py` làm đúng điều này bằng cách dùng chung một biến. Nếu bạn gọi hàm trực tiếp trong Python, hãy tự kiểm tra.

### Vì sao lấy `max` chứ không cộng dồn

Khi thêm một cạnh đã tồn tại, code lấy **`max(cũ, mới)`**:

```python
prev = self.out_edges[u].get(v, 0)
new_cnt = max(prev, count) if prev else count
```

**Vì sao?** Vì k-mer và bản đảo-bổ-sung của nó đại diện cho **cùng một phân tử DNA**, chỉ nhìn từ 2 phía. Nếu cộng dồn, `double_stranded=True` sẽ **nhân đôi coverage giả tạo** ở mọi cạnh mà hai chiều trùng nhau.

### Quy mô thật trên dữ liệu benchmark

```
reads: 2878 reads, k=31
distinct canonical 31-mers : 44,548
đỉnh đồ thị                : 87,716   (≈ 2 × 44,548 vì double-stranded)
cạnh đồ thị                : 89,096
```

Chú ý số đỉnh **xấp xỉ gấp đôi** số k-mer — đó là hệ quả trực tiếp của `double_stranded`.

---

<a id="6"></a>
## 6. `COMPACT-UNITIGS` — nén thành unitig

📁 `assembler/graph.py:183`

### Trực giác

Đi dọc đồ thị và **chỉ dừng ở chỗ phân nhánh** (bậc ≠ 1-vào-1-ra), chỗ **cụt**, hoặc chỗ **bắt đầu**. Mọi thứ đi qua giữa 2 điểm dừng là một "đoạn thẳng" → gộp thành 1 unitig.

### Mã giả

```text
COMPACT-UNITIGS(G):
    UG = đồ thị rỗng
    đã_thăm = {}                       # tập k-mer (cạnh) đã dùng

    # ── Pha 1: xuất phát từ mọi đỉnh KHÔNG "1-vào-1-ra" ──
    với mỗi u trong sort(G.nodes):
        nếu G.is_linear(u): continue            # bỏ qua đỉnh giữa đường
        với mỗi v trong sort(G.out_edges[u]):
            km = u + v[-1]
            nếu km trong đã_thăm: continue
            đã_thăm += km
            seq    = [u, v[-1]]                 # chuỗi ký tự
            counts = [G.out_edges[u][v]]        # coverage từng k-mer
            curr   = v
            trong khi G.is_linear(curr):         # cứ đi tiếp
                nxt = đỉnh ra duy nhất của curr
                nếu curr + nxt[-1] trong đã_thăm: break
                đã_thăm += curr + nxt[-1]
                seq    += nxt[-1]
                counts += [G.out_edges[curr][nxt]]
                curr   = nxt
            UG.ADD-UNITIG(seq, counts)

    # ── Pha 2: các vòng tròn cô lập ──
    # Mọi đỉnh trên vòng đều "1-vào-1-ra" → Pha 1 KHÔNG BAO GIỜ chạm tới
    với mỗi (u, v) chưa thăm:
        đi vòng cho đến khi quay lại u → ADD-UNITIG

    # ── Nối unitig: cuối u trùng đầu v  <=>  u.end_k1 == v.start_k1 ──
    starts[ut.start_k1].append(uid)
    ends[ut.end_k1].append(uid)
    với mỗi k1 có cả trong starts và ends:
        với u trong ends[k1], v trong starts[k1]:
            UG.add_edge(u, v)
    trả về UG
```

### Ví dụ chạy thật: `ACGTTGCA`, k=4

```
Trước (đồ thị k-mer):
    ACG → CGT → GTT → TTG → TGC → GCA
    is_linear: ACG=False (không có vào), CGT=True, GTT=True, TTG=True, TGC=True, GCA=False (không có ra)

Pha 1: bắt đầu từ ACG (không linear)
    → đi: ACG→CGT→GTT→TTG→TGC→GCA
    → dừng vì GCA không linear
Sau:
    unitig 0: seq = "ACGTTGCA", counts = [20,20,20,20,20]
    không có cạnh nào (chỉ 1 unitig, không có gì để nối)
```

Đúng như chạy thật:

```
unitigs: {0: ('ACGTTGCA', [20, 20, 20, 20, 20])}
edges  : {}
```

### Pha 2 quan trọng thế nào

Xét vòng thuần: các k-mer `ACGT → CGTA → GTAC → TACG → ACGT` (k=4).

Mọi đỉnh đều `is_linear = True`:

```
linear? {'ACG': True, 'CGT': True, 'GTA': True, 'TAC': True}
```

Nếu **chỉ có Pha 1**, vòng này **biến mất hoàn toàn** khỏi kết quả. Pha 2 cứu nó:

```
unitig 0: "ACGTACG" (vòng khép kín, tự nối với chính nó)
edges   : {0: [0]}          ← self-loop
```

Repo có test riêng cho đúng tình huống này: `test_pure_isolated_cycle_preserved`.

### Vì sao nén quan trọng

```
87,716 đỉnh, 89,096 cạnh  ──nén──►  6,378 unitig, 7,904 cạnh
```

Đồ thị nhỏ đi **~14 lần**. Mọi thuật toán sau đó chạy trên đồ thị này → nhanh hơn nhiều bậc.

### `start_k1` và `end_k1` là gì?

Đây là **hai "tay nắm"** ở hai đầu unitig, mỗi cái dài đúng `k-1` ký tự.

```python
@property
def start_k1(self) -> str:
    return self.seq[:self.k - 1]      # k-1 ký tự ĐẦU

@property
def end_k1(self) -> str:
    return self.seq[-(self.k - 1):]   # k-1 ký tự CUỐI
```

**Một câu:** chúng là **đỉnh đầu và đỉnh cuối** của unitig trong đồ thị de Bruijn gốc.

Vì trong de Bruijn graph, **đỉnh = `(k-1)`-mer**, và unitig chỉ là một chuỗi các đỉnh nối liền nhau. Nên:

- `start_k1` = đỉnh nơi unitig **bắt đầu**
- `end_k1` = đỉnh nơi unitig **kết thúc**

### Ví dụ: `ACGTTGCA`, k=5

```
unitig seq = ACGTTGCA      (8 ký tự, k=5 nên k-1 = 4)
             ├──┤
             ACGT   = start_k1   (4 ký tự ĐẦU)
                 └──┤
                 TGCA = end_k1   (4 ký tự CUỐI)
```

Đúng như chạy thật:

```
start_k1 = seq[:4]  = 'ACGT'
end_k1   = seq[-4:] = 'TGCA'
```

Trong đồ thị k-mer ban đầu (với `k=5`, **đỉnh là 4-mer**):

```
ACGT → CGTT → GTTG → TTGC → TGCA
 ↑                            ↑
 đỉnh ĐẦU                    đỉnh CUỐI
 = "ACGT" = start_k1          = "TGCA" = end_k1
```

**Quy tắc nhớ:** độ dài của `start_k1` và `end_k1` **luôn bằng `k-1`**, vì đó chính là kích thước đỉnh của de Bruijn graph.

Với `k=5` → đỉnh là 4-mer. Với `k=31` (mặc định) → đỉnh là 30-mer.

### Công dụng: nối các unitig lại thành đường đi

Đây là **mục đích duy nhất** của hai thuộc tính này. Hai unitig nối được với nhau khi và chỉ khi:

```text
u.end_k1 == v.start_k1
```

Nghĩa là: **tay nắm cuối của `u` khớp với tay nắm đầu của `v`**.

Chạy thật với 2 unitig:

```
u1 = AAAACCC      end_k1   = "ACCC"
u2 = ACCCGGG      start_k1 = "ACCC"

"ACCC" == "ACCC"  →  NỐI ĐƯỢC  →  u1 → u2
```

Chuỗi nối ra: `AAAACCC` + `GGG` = `AAAACCCGGG`

Chú ý phần `GGG` = `u2.seq[k-1:]` — **bỏ `k-1` ký tự đầu** vì đã có trong `u1`.

### Ví dụ thật với đồ thị có phân nhánh

```
unitig 0: ACGTTGC        start_k1="ACGT"  end_k1="TTGC"
unitig 1: TTGCATTTT      start_k1="TTGC"  end_k1="TTTT"
unitig 2: TTGCGGGG       start_k1="TTGC"  end_k1="GGGG"

cạnh: 0 → 1, 0 → 2
```

Kiểm chứng từng cạnh:

```
0 → 1 :  end_k1(0)="TTGC"  ==  start_k1(1)="TTGC"   ✓
0 → 2 :  end_k1(0)="TTGC"  ==  start_k1(2)="TTGC"   ✓
```

Vì `"TTGC"` xuất hiện ở **2 unitig** (`1` và `2`), unitig `0` toả ra **2 cạnh** → đó chính là **điểm phân nhánh**.

Code hiện thực bằng **hai bảng tra ngược** để không phải so từng cặp `O(n²)`:

```python
starts = {}      # start_k1  ->  danh sách unitig BẮT ĐẦU bằng chuỗi đó
ends   = {}      # end_k1    ->  danh sách unitig KẾT THÚC bằng chuỗi đó

với mỗi uid, ut trong UG.unitigs:
    starts[ut.start_k1].append(uid)
    ends[ut.end_k1].append(uid)

với mỗi k1 có mặt trong CẢ HAI bảng:
    với u trong ends[k1], v trong starts[k1]:
        UG.add_edge(u, v)
```

Đây là biến đổi `O(n²)` → `O(n)`: chỉ cần nhóm theo chuỗi, rồi ghép các nhóm trùng khoá.

### Vì sao KHÔNG thể so cả chuỗi

Nếu ai đó nghĩ "nối khi `u1.seq` là hậu tố của `u2.seq`" thì **sai**:

```
u1 = AAAACCC
u2 = ACCCGGG

u1.seq có là hậu tố của u2.seq?  "AAAACCC" in "ACCCGGG"  →  False  ✗
```

Nhưng `end_k1(u1) == start_k1(u2)` lại **đúng** → nối được.

**Vì sao?** Vì hai unitig chỉ **chia sẻ phần chồng `k-1` ký tự**, chứ `u2` không chứa toàn bộ chuỗi của `u1`. Đây là bản chất của de Bruijn: các đỉnh kề nhau chỉ chồng nhau `k-1`, không chồng cả chuỗi.

### Trường hợp đặc biệt: vòng tròn → tự nối chính mình

Với unitig là một vòng kín, `start_k1 == end_k1`:

```
k=4, k-mers ACGT→CGTA→GTAC→TACG→ACGT
unitig seq = ACGTACG        start_k1 = "ACG"
                            end_k1   = "ACG"     ← bằng nhau!

⇒ unitig 0 → unitig 0       (self-loop)
```

Chạy thật: `edges: {0: [0]}`. Đây là lý do `start_k1`/`end_k1` hoạt động **đúng cả với vòng** mà không cần code riêng — cơ chế "ghép theo tay nắm" tự xử lý được.

### Tóm tắt

| Khái niệm | Ý nghĩa | Công thức |
|---|---|---|
| `start_k1` | Đỉnh **đầu** của unitig trong DBG | `seq[:k-1]` |
| `end_k1` | Đỉnh **cuối** của unitig trong DBG | `seq[-(k-1):]` |
| Điều kiện nối | `u` nối được `v` | `u.end_k1 == v.start_k1` |
| Chuỗi sau nối | Bỏ phần chồng | `u.seq + v.seq[k-1:]` |
| Vòng kín | Tự nối | `start_k1 == end_k1` |

`path_sequence(path)` nối các unitig lại, **bỏ phần chồng `k-1` base** ở mỗi bước:

```text
path_sequence([u0, u1, u2]):
    result = u0.seq
    với mỗi u tiếp theo:
        result += u.seq[k-1:]        # bỏ k-1 base đầu vì đã có trong chuỗi trước
    trả về result
```

**Lưu ý quan trọng:** `path_sequence` **không kiểm tra** `end_k1 == start_k1`. Nó tin rằng đường đi đã hợp lệ. Nếu bạn tự tạo đường đi sai, nó sẽ **âm thầm** ghép ra chuỗi rác.

---

<a id="7"></a>
## 7. `REMOVE-TIPS` — cắt nhánh cụt

📁 `assembler/tips.py:17`

### Trực giác

Lỗi giải trình tự tạo ra những đoạn ngắn "lòi ra" khỏi đường chính (hoặc nằm lơ lửng một mình). Chúng **ngắn + coverage thấp** → xoá.

### Ba loại "tip"

```
        ┌──► (tip cụt)      đường cụt, có vào không ra
   ─────┤
        └──► ═══════►       đường chính (backbone)

   (tip lơ lửng)  ◄── không vào, không ra, nằm một mình

   ──► (tip đầu)  ─────►    không vào, có ra
```

### Mã giả

```text
REMOVE-TIPS(UG, max_tip_len = 2*k, max_tip_cov = None,
                 min_isolated_cov = 1.5, max_iters = 20):
    tổng_xoá = 0
    lặp tối đa max_iters lần:
        xoá = {}                                   # gom rồi xoá CÙNG LÚC

        với mỗi (uid, ut) trong UG.unitigs:
            nếu uid trong xoá HOẶC ut.length > max_tip_len: continue

            indeg  = UG.indeg(uid)
            outdeg = UG.outdeg(uid)

            # ── (1) Lơ lửng: không vào, không ra ──
            nếu indeg == 0 và outdeg == 0:
                nếu ut.cov <= min_isolated_cov: xoá += uid
                continue

            # ── (2) Out-tip: có vào, không ra ──
            nếu outdeg == 0 và indeg >= 1:
                nếu max_tip_cov != None và ut.cov > max_tip_cov: continue
                với mỗi cha p của uid:
                    siblings = các con của p (trừ uid, trừ đã xoá)
                    nếu tồn tại sib trong siblings MẠNH-HƠN sib, ut:
                        xoá += uid; break
                continue

            # ── (3) In-tip: không vào, có ra ──
            nếu indeg == 0 và outdeg >= 1:
                nếu max_tip_cov != None và ut.cov > max_tip_cov: continue
                với mỗi con s của uid:
                    siblings = các cha của s (trừ uid, trừ đã xoá)
                    nếu tồn tại sib trong siblings MẠNH-HƠN sib, ut:
                        xoá += uid; break

        nếu xoá rỗng: dừng
        xoá tất cả uid trong xoá
        tổng_xoá += |xoá|
    trả về tổng_xoá
```

### "Mạnh hơn" nghĩa là gì

📁 `assembler/tips.py:8`

```text
MẠNH-HƠN(sib_cov, sib_len, tip_cov, tip_len):
    nếu sib_len > tip_len  và  sib_cov >= 0.5 * tip_cov:  return True   # (A) dài hơn hẳn
    nếu sib_cov > tip_cov:                                return True   # (B) phủ tốt hơn
    nếu sib_len >= tip_len và  sib_cov >= tip_cov:        return True   # (C) hơn cả hai
    return False
```

Bảng chân trị chạy thật:

| Anh em `(cov, len)` | Tip `(cov, len)` | Kết quả | Lý do |
|---|---|---|---|
| (20, 100) | (10, 50) | **True** | dài gấp đôi, cov gấp đôi (A) |
| (2, 100) | (10, 50) | False | dài hơn nhưng cov < 50% (A) thất bại |
| (20, 10) | (10, 50) | **True** | ngắn hơn nhưng cov cao hơn (B) |
| (10, 10) | (10, 50) | False | ngắn hơn, cov bằng → không hơn |
| (10, 50) | (10, 50) | **True** | bằng hết, `>=` cho qua (C) |

**Triết lý:** nhánh dài hơn được **nới lỏng** yêu cầu coverage (chỉ cần ≥ 50%). Nhánh ngắn hơn phải có coverage **cao hơn tuyệt đối** mới được coi là "anh cả".

### Ví dụ chạy thật

```
backbone = AAAACCCCGGGGTTTT   (cov 20)
out_tip  = CCCCT              (cov 1)   # lòi ra từ CCCC
in_tip   = TCCCC              (cov 1)   # chĩa vào CCCC
k = 5
```

Trước khi cắt:

```
unitig 0: "AAAACCCC"       cov=20  in=0 out=2   ← backbone đầu
unitig 1: "CCCCGGGGTTTT"   cov=20  in=2 out=0   ← backbone cuối
unitig 2: "CCCCT"          cov=1   in=2 out=0   ← out-tip
unitig 3: "TCCCC"          cov=1   in=0 out=2   ← in-tip
edges: {0: [1, 2], 3: [1, 2]}
```

Sau khi cắt: còn `["AAAACCCC", "CCCCGGGGTTTT"]`, xoá **2** tip.
Sau `recompact`: còn **1 contig** `AAAACCCCGGGGTTTT`.

### Chi tiết: vì sao gom rồi xoá cùng lúc

Nếu xoá ngay trong vòng lặp, việc xoá unitig A có thể làm unitig B "trở thành" tip (mất hết anh em) — dẫn tới xoá dây chuyền không kiểm soát. Gom lại rồi xoá **một lượt** làm hành vi ổn định và dễ dự đoán hơn; nhiều vòng lặp sẽ xử lý phần còn lại.

### Điểm cần biết: vòng tròn tự nối KHÔNG bị cắt

Unitig vòng `"ACGTACG"` có `indeg = outdeg = 1` → không rơi vào cả 3 trường hợp trên → **an toàn**. Kiểm chứng: `REMOVE-TIPS` trả về `0` cho unitig vòng. Đây là hành vi đúng, nếu không mọi plasmid sẽ bị xoá.

### Trên dữ liệu thật

```
round 1: xoá 1,164 tips
round 2: xoá 4 tips
round 3: 0 → dừng
```

**1,164 tips ở vòng 1** là con số rất lớn — vì `min_count` mặc định là `1`, mọi k-mer lỗi đều lọt vào đồ thị. Bước này là "máy lọc nhiễu" chính của pipeline.

---

<a id="8"></a>
## 8. `SIMPLE-BUBBLES` — pop bong bóng đơn

📁 `assembler/bubbles.py:74`

### Trực giác

Hai đoạn thẳng **song song**, nối **cùng `s`** và **cùng `t`** → đây là 1 SNP/indel giữa 2 haplotype. Giữ đoạn khoẻ hơn, xoá đoạn kia, **dồn coverage** sang đoạn giữ lại.

```
        ┌──► [nhánh A, cov 25] ──┐
   s ───┤                        ├───► t
        └──► [nhánh B, cov 10] ──┘
```

### Mã giả

```text
SIMPLE-BUBBLES(UG, max_len = 4*k, min_identity = 0.7):
    popped = 0
    lặp:
        # gom các đoạn THẲNG NGẮN theo cặp (cha, con)
        nhóm = {}
        với mỗi (uid, ut) trong UG.unitigs:
            nếu UG.indeg(uid) != 1 hoặc UG.outdeg(uid) != 1: continue
            nếu ut.length > max_len: continue
            s = cha duy nhất của uid
            t = con duy nhất của uid
            nếu s == uid hoặc t == uid hoặc s == t: continue
            nhóm[(s, t)].append(uid)

        thay_đổi = False
        với mỗi ((s,t), branches) trong sort(nhóm):
            branches = [b trong branches còn tồn tại]
            nếu |branches| < 2: continue

            # xếp hạng: coverage cao → dài hơn → uid nhỏ
            branches.sort(giảm dần theo (cov, length, -uid))
            winner = branches[0]

            losers = [b trong branches[1:]
                      nếu ĐỘ-GIỐNG(winner.seq, b.seq, min_identity) >= min_identity]
            nếu losers rỗng: continue        # 2 nhánh quá khác → KHÔNG phải 1 locus

            DỒN-COVERAGE(winner ← losers)
            xoá mọi b trong losers
            popped += 1                      # đếm NHÓM, không đếm unitig
            thay_đổi = True

        nếu không thay_đổi: dừng
    trả về popped
```

### Hai hàm phụ

```text
ĐỘ-GIỐNG(a, b, min_identity):                     # bubbles.py:49
    max_len = max(len(a), len(b))
    nếu max_len == 0: return 1.0
    # cắt tỉa nhanh: chênh lệch độ dài quá lớn thì chắc chắn không giống
    nếu |len(a)-len(b)| / max_len > (1 - min_identity): return 0.0
    d = LEVENSHTEIN(a, b)
    return 1.0 - d / max_len

LEVENSHTEIN(a, b):                                # bubbles.py:11
    nếu a == b: return 0
    # CẮT tiền tố chung và hậu tố chung TRƯỚC
    p = độ dài tiền tố chung
    s = độ dài hậu tố chung (không chồng lên tiền tố)
    a = a[p : len(a)-s]
    b = b[p : len(b)-s]
    nếu a hoặc b rỗng: return len còn lại của bên kia
    # DP Levenshtein chuẩn trên phần lõi
    prev = [0..len(b)]
    với i, ca trong a:
        curr = [i] + [0]*len(b)
        với j, cb trong b:
            curr[j] = min(prev[j]+1, curr[j-1]+1, prev[j-1] + (ca != cb))
        prev = curr
    return prev[len(b)]
```

**Vì sao cắt tiền/hậu tố trước?** Hai alen thường chỉ khác nhau vài base **ở giữa**, hai đầu giống hệt. Cắt đi phần giống giúp DP chạy trên chuỗi lõi rất nhỏ → nhanh hơn nhiều lần. Với chuỗi 1,700bp khác nhau 4 base, DP đầy đủ là 1,700² ≈ 2.9 triệu ô; sau khi cắt chỉ còn vài chục ô.

### `min_identity` là gì?

**Một câu:** `min_identity` là **ngưỡng "đủ giống"** để coi hai nhánh là **cùng một locus** (tức là cùng một vị trí gen, chỉ khác nhau do đột biến).

```python
losers = [b for b in branches[1:]
          if sequence_identity(winner.seq, b.seq, min_identity=min_identity) >= min_identity]
```

Nếu độ giống **≥** ngưỡng → hai nhánh là **cùng locus** → xoá nhánh yếu hơn (gộp lại).
Nếu **<** ngưỡng → hai nhánh là **hai vị trí khác nhau** (ví dụ 2 gen paralog thật) → **giữ cả hai**.

### Công thức "độ giống"

```text
identity(a, b) = 1 - LEVENSHTEIN(a, b) / max(len(a), len(b))
```

Đây là **khoảng cách sửa đổi chuẩn hoá** (normalized edit distance). Ví dụ chạy thật:

| a | b | dist | maxlen | identity |
|---|---|---|---|---|
| `TTTGGGATC` | `TTTGAGATC` | 1 | 9 | **0.8889** |
| `CATTCGAGCTAGTCA` | `CATTTGCAACCGTCA` | 5 | 15 | **0.6667** |
| `AAAAA` | `AAAAA` | 0 | 5 | 1.0000 |
| `AAAAA` | `AAAAAA` | 1 | 6 | 0.8333 |

### Ảnh hưởng thực tế: tham số này quyết định "gộp mạnh" hay "giữ thận trọng"

Chạy thật với bong bóng 1 SNP, hai nhánh có identity thật **0.8889**:

| `min_identity` | Kết quả | Diễn giải |
|---|---|---|
| `0.50` | popped=1, còn **3** unitig | gộp (nhánh hap2 bị xoá) |
| `0.75` | popped=1, còn **3** unitig | gộp |
| `0.85` | popped=1, còn **3** unitig | gộp |
| **`0.89`** | popped=**0**, còn **4** unitig | **giữ cả hai** (0.8889 < 0.89) |
| `0.95` | popped=0, còn 4 unitig | giữ cả hai |

**Đọc bảng này:** ngưỡng `0.89` chỉ **hơn identity thật 0.0001** là đủ để thuật toán **từ chối gộp**. Đây là ngưỡng rất nhạy — nên tham số mặc định `0.7` là "khá lỏng" (gộp nhiều).

**Hai thái cực:**

```
min_identity THẤP (0.5)  →  gộp mạnh   →  ít contig, N50 cao, mất alen dị hợp
min_identity CAO (0.95)  →  giữ nhiều  →  nhiều contig, bảo toàn alen, N50 thấp
```

### Vì sao cần cả `min_identity` lẫn cắt tỉa?

Tưởng như `min_identity` chỉ cần xuất hiện ở dòng `>= min_identity` (dòng 895). Nhưng nó còn xuất hiện **lần thứ hai** trong `sequence_identity`, ở vai trò khác: **điều kiện cắt tỉa**.

```python
if abs(len(a) - len(b)) / max_len > (1.0 - min_identity) + 1e-9:
    return 0.0                    # ← thoát NGAY, không chạy DP
```

**Đây là tối ưu hoá chính xác, không phải xấp xỉ.** Chứng minh:

```text
identity = 1 - dist/max
mà dist >= |len(a) - len(b)|          (mỗi phép thêm/bớt làm đổi độ dài 1)
⇒ identity <= 1 - |len(a)-len(b)|/max = min_len/max

Nếu min_len/max < min_identity
⇒ identity < min_identity  (CHẮC CHẮN không đạt)
⇒ trả 0 ngay là ĐÚNG, không cần tính
```

Tôi kiểm chứng bằng 20.000 cặp chuỗi ngẫu nhiên với ngưỡng ngẫu nhiên — **0 lần** quyết định khác nhau giữa có/không cắt tỉa. Nên nó **không làm sai kết quả**.

**Công dụng thật: tiết kiệm thời gian.** Đo thật:

```
5000bp vs 500bp, min_identity=0.9:
   có cắt tỉa  → 0.005 ms    (thoát ngay)
   không cắt   → phải chạy DP đầy đủ

5000bp vs 5000bp (cùng độ dài), min_identity=0.9:
   cắt tỉa KHÔNG kích hoạt  → vẫn chạy DP, ~2580 ms
```

Điểm cần nhớ: **cắt tỉa chỉ giúp khi độ dài chênh lệch**. Với hai nhánh cùng độ dài (trường hợp phổ biến — SNP), nó **không giúp gì**, DP vẫn chạy đầy đủ. Đó là lý do `LEVENSHTEIN` còn có tối ưu thứ hai: cắt tiền tố/hậu tố chung.

### Tương tác với `max_len`

`min_identity` **không phải** điều kiện duy nhất để xoá. Phải qua **cả hai** cửa:

```python
if ut.length > max_len:          continue    # cửa 1: độ dài
if identity < min_identity:      continue    # cửa 2: độ giống
```

Chạy thật với nhánh dài 15bp, `k=5` (`max_len` mặc định `= 4k = 20`):

| `max_len` | popped |
|---|---|
| 10 | **0** (nhánh 15 > 10 → bị loại từ cửa 1) |
| 14 | **0** |
| **15** | **1** (vừa đủ) |
| 20 | 1 |

Nên khi điều chỉnh `min_identity`, hãy nhớ `max_len` có thể đang **chặn trước** — sửa `min_identity` sẽ không có tác dụng gì.

```text
DỒN-COVERAGE(winner ← losers):                    # bubbles.py:60
    bonus = round(tổng cov(losers))
    nếu bonus <= 0: return
    với mỗi uid trong winner:
        ut.kmer_counts = [c + bonus cho mỗi c trong ut.kmer_counts]
```


### Ví dụ chạy thật

```
hap1 = AAACCCTTTGGGATCGATAG   (cov 25)
hap2 = AAACCCTTTGAGATCGATAG   (cov 10)   ← 1 SNP: G→A
k = 5
```

Đồ thị nén được:

```
unitig 0: "AAACCCTTTG"  cov=25  in=0 out=2
unitig 1: "GATCGATAG"   cov=25  in=2 out=0
unitig 2: "TTTGAGATC"   cov=10  in=1 out=1   ← nhánh hap2
unitig 3: "TTTGGGATC"   cov=25  in=1 out=1   ← nhánh hap1
edges: {0: [2, 3], 2: [1], 3: [1]}
```

Phân tích:
- unitig 2 và 3 đều `1-vào-1-ra`, cùng cha `0`, cùng con `1` → cùng nhóm `(0, 1)`.
- Xếp hạng: unitig 3 có cov 25 > unitig 2 cov 10 → **winner = 3**.
- Độ giống: `ĐỘ-GIỐNG("TTTGGGATC", "TTTGAGATC") = 1 - 1/9 = 0.889 ≥ 0.7` → hợp lệ → xoá unitig 2.

Kết quả:

```
unitig 3: counts [25,25,25,25,25] → [35,35,35,35,35]   (cộng 10)
recompact → "AAACCCTTTGGGATCGATAG", cov = 28.1
```

Đúng như chạy thật. Đây là "pop bong bóng" thành công: 1 locus dị hợp → 1 alen duy nhất.

---

<a id="9"></a>
## 9. `TOUR-BUS-LITE` — Dijkstra bắt bong bóng xa

📁 `assembler/bubbles.py:148`

### Vấn đề `SIMPLE-BUBBLES` không giải được

Hai nhánh khác nhau **không đi thẳng**: mỗi nhánh có nhiều đỉnh ở giữa. Nhìn từ `s` có 2 lối ra, rồi chúng gặp lại ở đâu đó xa hơn **qua nhiều bước**.

`SIMPLE-BUBBLES` chỉ nhìn các unitig **đơn lẻ** `1-vào-1-ra` cùng cha/con → bỏ sót hoàn toàn trường hợp này.

### Ví dụ chạy thật cho thấy rõ sự khác biệt

```
hap1 = ACGTAGGCATTCGAGCTAGTCAGGTACGA   (cov 25)
hap2 = ACGTAGGCAT + TTGCAACC + GTCAGGTACGA   (cov 10)   ← thay 8bp
k = 5
```

Đồ thị nén:

```
unitig 0: "ACGTAGGCATT"     len=11  cov=25  in=0 out=2
unitig 1: "CATTCGAGCTAGTCA" len=15  cov=25  in=1 out=1   ← đường hap1
unitig 2: "CATTTGCAACCGTCA" len=15  cov=10  in=1 out=1   ← đường hap2
unitig 3: "GTCAGGTACGA"     len=11  cov=25  in=2 out=0
edges: {0: [1, 2], 1: [3], 2: [3]}
```

**`SIMPLE-BUBBLES` thất bại** — trả về `0`:

```
ĐỘ-GIỐNG("CATTCGAGCTAGTCA", "CATTTGCAACCGTCA") = 1 - 5/15 = 0.667 < 0.7
```

Hai nhánh khác nhau 5 base trên 15 → dưới ngưỡng `min_identity = 0.7` của `SIMPLE-BUBBLES`.

**`TOUR-BUS-LITE` thành công** — collapse được `1`:

Nó so sánh **đường đầy đủ**, không phải riêng nhánh:

```
path 1 = "ACGTAGGCATTCGAGCTAGTCAGGTACGA"   (29bp)
path 2 = "ACGTAGGCATTTGCAACCGTCAGGTACGA"   (29bp)
ĐỘ-GIỐNG = 1 - 5/29 = 0.828 ≥ 0.78   ✓
```

**Đây là điểm cốt lõi:** cùng một cặp nhánh, `SIMPLE-BUBBLES` cho 0.667 (thất bại), `TOUR-BUS` cho 0.828 (thành công). Lý do: `TOUR-BUS` tính cả **phần sườn chung** hai bên, làm mẫu số lớn hơn → tỉ lệ giống cao hơn.

### Mã giả

```text
TOUR-BUS-LITE(UG, max_len = 6*k, min_identity = 0.78, max_visited = 64):
    overlap = k - 1
    collapsed = 0
    lặp:
        trong_vòng = 0
        candidates = sort(các uid có outdeg >= 2)

        với mỗi s trong candidates:
            nếu s không còn tồn tại hoặc outdeg(s) < 2: continue

            # ── Dijkstra CÓ GIỚI HẠN từ s ──
            dist   = {s: 0}
            parent = {s: None}
            pq     = [(0, s)]
            đã_thăm = 0
            xong_tại_s = False

            trong khi pq không rỗng và đã_thăm < max_visited và !xong_tại_s:
                (d, u) = pop_min(pq)
                nếu u không còn tồn tại hoặc d > dist[u]: continue
                đã_thăm += 1

                với mỗi v trong sort(succs(u)):
                    nếu v == s hoặc v không tồn tại: continue
                    # "khoảng cách" = số base MỚI thêm vào
                    step_len = len(v) - overlap
                    nd = d + max(1, step_len)
                    nếu nd > max_len: continue

                    nếu v CHƯA có dist:
                        dist[v] = nd
                        parent[v] = u
                        push(pq, (nd, v))
                    ngược lại:
                        # ── v ĐÃ có đường đi tới ⇒ 2 đường HỘI TỤ ──
                        p1 = đường hiện tại tới v (truy vết parent)
                        p2 = đường tới u rồi thêm v
                        nếu p1 == p2: continue
                        nếu có đỉnh trong p1/p2 đã bị xoá: continue

                        # cắt phần tiền tố chung (từ s tới điểm rẽ nhánh)
                        lca = 0
                        trong khi p1[lca+1] == p2[lca+1]: lca += 1
                        sub1 = p1[lca:]
                        sub2 = p2[lca:]
                        nếu |sub1| < 2 hoặc |sub2| < 2: continue

                        # đỉnh GIỮA của 2 đường phải RỜI NHAU
                        nếu tập(sub1[1:-1]) ∩ tập(sub2[1:-1]) != ∅: continue

                        nếu ĐỘ-GIỐNG(chuỗi(sub1), chuỗi(sub2), min_identity)
                           < min_identity: continue

                        # ── chọn winner theo độ "ủng hộ" ──
                        sup1 = (min_cov, tổng_weight) của đỉnh giữa sub1
                        sup2 = (min_cov, tổng_weight) của đỉnh giữa sub2
                        nếu sup1 >= sup2: win, lose = sub1, sub2
                        ngược lại:        win, lose = sub2, sub1

                        lose_inner = lose[1:-1]
                        win_inner  = win[1:-1]

                        nếu lose_inner không rỗng:
                            # CHỈ xoá nếu cha/con của các đỉnh đó nằm TRỌN trong lose
                            allowed = tập(lose)
                            safe = mọi x trong lose_inner:
                                       preds(x) ⊆ allowed và succs(x) ⊆ allowed
                            nếu !safe: continue        # nếu không, xoá sẽ làm đứt đồ thị
                            DỒN-COVERAGE(win_inner ← lose_inner)
                            xoá mọi x trong lose_inner
                        ngược lại:
                            XOÁ-CẠNH(lose[0], lose[1])  # 2 đường chỉ là 2 cạnh trực tiếp

                        collapsed += 1
                        trong_vòng += 1
                        xong_tại_s = True
                        break                        # sang s kế tiếp

        nếu trong_vòng == 0: dừng
    trả về collapsed
```

### Vì sao gọi là "tour bus"

Giống xe buýt du lịch: một **điểm đón** `s`, nhiều tuyến đi ra, kiểm tra xem có tuyến nào đến **cùng điểm** mà đông khách hơn → cắt tuyến ế.

### Ba giới hạn an toàn

| Tham số | Mặc định | Chặn điều gì |
|---|---|---|
| `max_len` | `6*k` | Không đi quá xa (bong bóng lớn hơn thì để `RESOLVE` xử lý) |
| `max_visited` | `64` | Không quét cả đồ thị từ mỗi `s` (giữ chi phí chấp nhận được) |
| `min_identity` | `0.78` | Không gộp 2 đường thật sự khác nhau (vd. 2 gen paralog) |

### Dấu vết Dijkstra thật

Trên ví dụ trên (`s = 0`, `max_len = 6*5 = 30`):

```
relax 0→1: dist=11        (step_len = 15 - 4 = 11)
relax 0→2: dist=11
relax 1→3: xử lý... 
converge tại 3: dist cũ=18, dist mới qua 2 = 18
```

Hai đường gặp nhau tại `3` → so `ĐỘ-GIỐNG` chuỗi đầy đủ → 0.828 → collapse.
Sau đó: `unitig 1.cov 25 → 35`, `unitig 2` bị xoá, `recompact` → **1 contig duy nhất**.

### Trên dữ liệu thật: đây mới là "người làm việc chính"

```
Mode C, round 1:
    tips       = 1,164
    simple     =    16
    tourbus    = 1,216    ← gấp 76 lần simple_bubbles
    superbubbles=   48
```

**1,216** lần collapse bởi `TOUR-BUS-LITE` so với **52** superbubble được giải trong toàn bộ Mode C. Nghĩa là: **phần lớn bong bóng bị dọn bởi `TOUR-BUS-LITE`, trước khi `FIND-EXIT`/`RESOLVE` kịp nhìn thấy chúng.**

Đây là điều README không nói rõ: dù repo tên là "superbubble assembler", trong thực tế `RESOLVE` chỉ nhận phần "thừa" mà tour-bus bỏ qua (bong bóng quá dài, quá phức tạp, hoặc không đủ giống).

---

<a id="10"></a>
## 10. `FIND-EXIT` — tìm đỉnh ra của superbubble

📁 `assembler/superbubble.py:44`

Đây là phần khó nhất. Đọc kỹ phần này là hiểu được toàn bộ repo.

### 10.1. Superbubble là gì (định nghĩa dễ hiểu)

Tập đỉnh `U` với `s, t ∈ U` là **superbubble tối tiểu** khi thoả **4 điều kiện**:

| # | Điều kiện | Nghĩa dễ hiểu |
|---|---|---|
| 1 | **Đến được** | Mọi đỉnh trong `U` đều đến được từ `s`, và đều đến được `t` |
| 2 | **Khép kín** | Đỉnh trong `U` (trừ `s, t`) chỉ nhận cạnh từ trong `U`; chỉ `s` nhận từ ngoài; chỉ `t` toả ra ngoài |
| 3 | **Không vòng** | Đồ thị con cảm sinh trên `U` là DAG |
| 4 | **Tối tiểu** | Không có `v` ở giữa mà `(s, v)` hoặc `(v, t)` cũng là superbubble |

Điều kiện (2) chính là "cổ chai": một lối vào, một lối ra, không rò rỉ hai bên.

### 10.2. Ý tưởng thuật toán

> **Đi lan rộng (BFS) từ `s`. Một đỉnh chỉ được "mở" khi TẤT CẢ các cạnh vào của nó đã được xét. Khi nào hàng đợi chỉ còn đúng 1 đỉnh và không còn đỉnh nào đang chờ, thì đỉnh đó chính là `t` — vì nó là điểm duy nhất mà mọi đường đều hội về.**

### 10.3. Mã giả

```text
FIND-EXIT(s):                                    # superbubble.py:44
    nếu s không có cạnh ra: return None

    queue    = deque([s])
    visited  = {}            # đã mở
    waiting  = {}            # đã thấy nhưng chưa đủ cạnh vào
    seen_in  = {}            # đếm số cạnh vào ĐÃ XÉT cho mỗi đỉnh

    trong khi queue không rỗng:
        u = queue.popleft()

        # ── Phòng vệ: không bao giờ mở 1 đỉnh 2 lần ──
        nếu u trong visited: return None
        visited += u

        nếu u không có cạnh ra: return None        # ngõ cụt → không thể có t

        với mỗi v trong adj[u]:
            nếu v == s HOẶC v trong visited: return None     # có vòng → loại
            seen_in[v] += 1

            # ★ ĐIỀU KIỆN QUYẾT ĐỊNH ★
            # len(radj[v]) = TỔNG số cạnh vào của v TRONG TOÀN ĐỒ THỊ
            nếu seen_in[v] == len(radj[v]):
                waiting -= v
                queue.append(v)                    # đủ điều kiện → MỞ
            ngược lại:
                waiting += v                        # còn chờ cạnh khác

        # ★ ĐIỀU KIỆN VÀNG: chỉ còn 1 đỉnh, không ai chờ ★
        nếu |queue| == 1 và waiting rỗng:
            t = queue[0]
            t_outs = adj[t]
            # G[U] phải vẫn là DAG
            nếu t trong t_outs: return None                 # tự trỏ về mình
            nếu tồn tại w trong t_outs mà w trong visited: return None   # cạnh ngược
            return (t, visited ∪ {t})

    return None
```

### 10.4. Vì sao dùng `len(radj[v])` của TOÀN ĐỒ THỊ lại là mẹo hay

Điều kiện "khép kín" (2) nói: đỉnh giữa **không được** nhận cạnh từ ngoài.

Nếu `v` có một cạnh vào từ ngoài vùng `s` đang xét → `seen_in[v]` **mãi mãi không đạt** `len(radj[v])` → `v` bị kẹt trong `waiting` → không bao giờ có `|queue|==1 && waiting rỗng` → trả `None`.

**Đó chính là cách điều kiện khép kín được kiểm tra miễn phí**, không cần BFS xuôi/ngược riêng như bản brute-force.

### 10.5. Chạy tay từng bước: bong bóng đơn giản

Đồ thị `0→{1,2}`, `1→3`, `2→3`:

```
step1: pop 0  | queue=[]     waiting=[]   visited=[]
   0→1: seen_in[1]=1/1  → MỞ   (queue=[1])
   0→2: seen_in[2]=1/1  → MỞ   (queue=[1,2])
step2: pop 1  | queue=[2]    waiting=[]   visited=[0]
   1→3: seen_in[3]=1/2  → CHỜ  (waiting={3})
step3: pop 2  | queue=[]     waiting=[3]  visited=[0,1]
   2→3: seen_in[3]=2/2  → MỞ   (queue=[3])
   |queue|==1 và waiting rỗng → t=3, không có cạnh ngược → TRẢ (3, {0,1,2,3})
```

Chú ý **step2**: `3` cần 2 cạnh vào (từ `1` và `2`). Chỉ sau khi `2` được xử lý thì `3` mới "đủ điều kiện". Đó là toàn bộ thuật toán.

### 10.6. Mười trường hợp biên — kết quả chạy thật

Đây là bảng quan trọng nhất để hiểu **khi nào thuật toán trả `None`**:

| Đồ thị | `FIND-EXIT(0)` | Lý do |
|---|---|---|
| `{0:{1,2}, 1:{3}, 2:{3}, 3:{}}` | **OK t=3** | bong bóng chuẩn |
| `{0:{1,2,3}, 1:{3}, 2:{3}, 3:{}}` | **OK t=3** | có cạnh tắt `0→3`, vẫn hợp lệ |
| `{0:{1,5},1:{2,3},2:{4},3:{4},4:{6},5:{6},6:{}}` | **OK t=6** | superbubble **lồng nhau** |
| `{0:{1,2},1:{3},2:{3},3:{4},4:{0}}` | **OK t=3** | vòng **ngoài** `t→…→s` không ảnh hưởng |
| `{0:{1,2},1:{3},2:{3},3:{0}}` | None | `t=3` có **cạnh ngược** về `visited` |
| `{0:{1,2},1:{3},2:{},3:{}}` | None | **ngõ cụt** tại `2` |
| `{0:{1,2},1:{3},2:{3},9:{1},3:{}}` | None | có **cửa vào ngoài** tại `1` |
| `{0:{1,2},1:{2,3},2:{1,3},3:{}}` | None | **vòng nội tại** (1↔2) |
| `{0:{0,1,2},1:{3},2:{3},3:{}}` | None | **tự trỏ** `0→0` |
| `{2-node chain 0→1}` | OK t=1 | nhưng bị lọc `\|U\|<=2` ở `SUPER-BUBBLES` |

Ba dòng đáng chú ý:

- **Cạnh tắt `0→3` vẫn hợp lệ.** Điều kiện khép kín không cấm cạnh `s→t` — nó chỉ cấm cạnh **cắt ngang**. Đây là lý do `RESOLVE` phải xoá cạnh tắt thủ công (xem §12).
- **Cửa vào ngoài** (`9→1`) làm `seen_in[1]` không bao giờ đạt ngưỡng → treo trong `waiting` → `None`. Đúng như thiết kế.
- **Vòng ngoài** `t→4→0` không ảnh hưởng: `4` nằm ngoài vùng `visited` khi xét `t`.

### 10.7. Chi tiết triển khai đáng lưu ý

Tôi đã chạy **38,241 lần gọi `FIND-EXIT`** trên đồ thị ngẫu nhiên để xem nhánh nào thực sự hoạt động:

```
calls              : 38,241
exit_ok            :  1,212     ← tìm được superbubble
exit_unsafe_blocked:    256     ← bị chặn bởi kiểm tra "t có cạnh ngược"
visited_hit        :      0     ← KHÔNG BAO GIỜ xảy ra
```

Nghĩa là: nhánh `if u in visited: return None` là **phòng vệ chết** trong thực tế (không thể xảy ra vì mỗi đỉnh chỉ được đẩy vào queue khi `seen_in` đạt đủ, mà mỗi cạnh vào chỉ được đếm một lần). Vẫn giữ lại vì nó rẻ và là lưới an toàn.

Ngược lại, kiểm tra `t` có cạnh ngược **thực sự cần thiết** — chặn 256 trường hợp sẽ trả về superbubble sai.

---

<a id="11"></a>
## 11. `SUPER-BUBBLES` — quét toàn đồ thị

📁 `assembler/superbubble.py:94`

### Mã giả

```text
SUPER-BUBBLES(graph, include_trivial=False):
    (adj, radj, nodes) = CHUẨN-HOÁ(graph)     # nhận cả UnitigGraph lẫn dict kề
    kết_quả = []

    với mỗi s trong sort(nodes):
        nếu !include_trivial và outdeg(s) < 2: continue    # không thể là cửa vào
        found = FIND-EXIT(s)
        nếu found == None: continue
        (t, U) = found
        nếu !include_trivial và |U| <= 2: continue          # bong bóng tầm thường
        kết_quả.append(Superbubble(
            entrance = s,
            exit     = t,
            interior = U - {s, t},
            nodes    = U,
        ))
    trả về kết_quả
```

### Vì sao chỉ cần thử mọi `s`, không cần thử mọi cặp `(s,t)`

Vì `FIND-EXIT(s)` đã trả về superbubble **tối tiểu** cho `s` đó. Đó là toàn bộ giá trị của thuật toán Onodera 2013: từ `O(V²)` cặp xuống `O(V)` lần gọi.

### `include_trivial` là gì

**Một câu:** cờ này quyết định **có tính các "superbubble tầm thường" hay không** — tức những cặp `(s, t)` mà vùng giữa **rỗng** (chỉ là một cạnh `s→t` hoặc một đoạn thẳng, **không có nhánh song song nào**).

Lý do nó tồn tại: về **định nghĩa toán học**, một cạnh đơn `s→t` vẫn thoả mãn đủ 4 điều kiện của superbubble (đến được, khép kín, không vòng, tối tiểu). Nhưng về **ý nghĩa sinh học**, nó **không phải bong bóng** — không có gì để "chọn" cả. Giữ nó chỉ làm nhiễu danh sách và tốn công `RESOLVE` mà không mang lại thông tin.

### Hai bộ lọc trong code

```python
for s in nodes:
    if not include_trivial and len(adj.get(s, ())) < 2:
        continue                    # ← bộ lọc 1: s phải có ≥ 2 cạnh ra
    found = find_exit(adj, radj, s)
    if found is None: continue
    t, u_set = found
    if not include_trivial and len(u_set) <= 2:
        continue                    # ← bộ lọc 2: |U| phải > 2
```

### Bộ lọc nào thực sự có tác dụng?

Tôi thử **nghiệm** điều này: nếu `outdeg(s) >= 2` (qua bộ lọc 1), thì có bao giờ `|U| <= 2` (bị bộ lọc 2 loại) không?

**Chứng minh: không bao giờ.**
- `outdeg(s) >= 2` → `s` có ≥ 2 cạnh ra.
- `FIND-EXIT` đẩy **cả hai** đỉnh con vào `visited` (hoặc `queue`).
- ⇒ `U` chứa `s` **cộng ≥ 2 đỉnh khác** ⇒ `|U| >= 3`.

Kiểm chứng bằng brute-force: **462,406** trường hợp có `outdeg(s) >= 2` → **0 lần** `|U| <= 2`.

**Kết luận:** bộ lọc 2 ([superbubble.py:109](assembler/superbubble.py#L109)) là **code chết** — không bao giờ chạy. Chỉ bộ lọc 1 (dòng 103) có tác dụng thật.

### Bảng hành vi chạy thật

| Đồ thị | `include_trivial=False` | `include_trivial=True` |
|---|---|---|
| chuỗi `0→1` | `[]` | `[(0,1,[0,1])]` |
| chuỗi `0→1→2` | `[]` | `[(0,1,[0,1]), (1,2,[1,2])]` |
| bong bóng `0→{1,2}→3` | `[(0,3,[0,1,2,3])]` | **giống hệt** |
| diamond có shortcut `0→{1,2,3}→3` | `[(0,3,[0,1,2,3])]` | **giống hệt** |

Đọc bảng: với **bong bóng thật**, cờ này **không đổi gì**. Nó chỉ có tác dụng trên **đoạn thẳng**.

Với `include_trivial=True`, chuỗi 3 đỉnh cho ra **2 superbubble** `(0,1)` và `(1,2)` — nhưng đó chỉ là **từng cạnh đơn lẻ** được "thăng cấp" thành superbubble. Không có ý nghĩa sinh học.

### Ai gọi `include_trivial=False`?

Mọi nơi trong pipeline:

```python
# resolve_superbubbles
sbs = [sb for sb in find_superbubbles(ug, include_trivial=False) ...]
```

`resolve_superbubbles` **luôn** dùng `False`. Nếu dùng `True`, nó sẽ cố "giải" từng cạnh đơn — vô nghĩa và rất chậm (mỗi cạnh thành 1 superbubble).

Cờ này chỉ hữu ích cho **kiểm thử**: `tests/test_brute.py` chạy cả hai chế độ để so sánh với `BRUTE-SUPERBUBBLES`, xác nhận hai cài đặt **định nghĩa giống nhau** kể cả ở trường hợp biên.


### Vì sao vẫn tìm được superbubble lồng nhau

Chạy thật trên `{0:{1,5},1:{2,3},2:{4},3:{4},4:{6},5:{6},6:{}}`:

```
FIND-EXIT(0) → (6, {0,1,2,3,4,5,6})    ← vỏ ngoài
FIND-EXIT(1) → (4, {1,2,3,4})          ← lõi trong
```

Vì vòng lặp thử **mọi** `s`, cả hai đều được tìm thấy.

### Đối chứng vàng: `BRUTE-SUPERBUBBLES`

📁 `tests/test_brute.py:63`

Đây là "đáp án chuẩn" — cài đặt **trực tiếp từ định nghĩa**, chậm nhưng chắc chắn đúng:

```text
BRUTE-SUPERBUBBLES(G):
    với mỗi cặp (s, t), s != t:
        # (1) Đến được: BFS xuôi từ s, KHÔNG đi quá t
        fwd = BFS-XUÔI(s, dừng_tại=t)
        nếu t không trong fwd: loại

        # (2) Khép kín: BFS ngược từ t, KHÔNG vượt s
        bwd = BFS-NGƯỢC(t, dừng_tại=s)
        nếu fwd != bwd: loại

        # (3) Không vòng: Kahn trên đồ thị con cảm sinh
        nếu không phải DAG(fwd): loại

        ứng_viên[(s,t)] = fwd

    # (4) Tối tiểu
    với mỗi (s,t) trong ứng_viên:
        nếu tồn tại v ở giữa mà (s,v) hoặc (v,t) cũng là ứng_viên: loại

    trả về các cặp còn lại
```

Bộ test so sánh `FIND-EXIT` vs `BRUTE-SUPERBUBBLES` trên:

| Bộ test | Số lượng |
|---|---|
| Đồ thị biên thủ công | 10 case + 2 chế độ `include_trivial` |
| Đồ thị có hướng ngẫu nhiên | 250 (N=4..15, p=0.15/0.25/0.35) |
| DAG ngẫu nhiên có cài sẵn superbubble | 150 (N=6..18, 1/3 có cạnh ngược tạo vòng) |

Kết quả: **11 test đều PASS**. Nếu `FIND-EXIT` sai một chi tiết nhỏ, test sẽ nổ ngay.

---

<a id="12"></a>
## 12. `RESOLVE` — chọn đường tốt nhất

📁 `assembler/superbubble.py:117` và `:174`

Đã biết `s`, `t`, và vùng giữa. Giờ chọn **một đường tốt nhất** từ `s` đến `t` rồi xoá phần còn lại.

Vì vùng giữa là DAG (điều kiện 3), ta dùng **quy hoạch động trên thứ tự topo** — giống tìm "con đường nhiều tài sản nhất" trong một cây gia phả.

### 12.1. Chấm điểm một đường

```text
SCORE(đường) = (bottleneck_cov, tổng_weight, -số_đỉnh)

Trong đó:
    bottleneck_cov = coverage NHỎ NHẤT trên đường   ← ưu tiên số 1
    tổng_weight    = tổng total_weight các đỉnh     ← ưu tiên số 2
    -số_đỉnh       = âm số đỉnh                    ← ưu tiên số 3 (âm → thích đường NGẮN)
```

So sánh theo **thứ tự từ điển**: ưu tiên **điểm yếu nhất trên đường vẫn cao**. Triết lý: đường có trung bình cao nhưng một đoạn cực thấp là đường **không đáng tin**, vì đoạn thấp đó có thể là nhiễu.

### 12.2. Mã giả DP

```text
CHỌN-ĐƯỜNG-TỐT-NHẤT(ug, sb):
    # ── 1. Sắp thứ tự topo bằng Kahn ──
    topo = KAHN(đồ_thị_con(sb.nodes))
    nếu |topo| != |sb.nodes|: return None          # có vòng → bỏ (an toàn)

    # ── 2. DP ──
    best   = {sb.entrance: (+∞, 0, 0)}             # ★ chú ý: +∞
    parent = {sb.entrance: None}

    với mỗi u trong topo:
        nếu u không trong best: continue           # không đến được từ entrance
        (b_cov, tot_w, neg_len) = best[u]

        với mỗi v trong sub_adj[u]:
            nếu v == sb.exit:
                cand = (b_cov, tot_w, neg_len - 1)         # exit không tính cov
            ngược lại:
                cand = (min(b_cov, cov(v)),
                        tot_w + total_weight(v),
                        neg_len - 1)
            nếu v chưa có HOẶC cand > best[v]:
                best[v]   = cand
                parent[v] = u

    nếu sb.exit không trong parent: return None
    return TRUY-VẾT(parent, sb.exit)
```

### 12.3. Chạy tay bảng DP thật

Ví dụ 7 đỉnh từ `tests/test_units.py` (3 haplotype lồng nhau):

```
s = 2, t = 5, interior = [0, 1, 3, 4, 6]
topo  = [2, 0, 1, 3, 4, 6, 5]
cov   = {0:30, 1:10, 2:30, 3:10, 4:5, 5:30, 6:30}

Cạnh: 2→0, 2→1, 0→6, 1→3, 1→4, 3→6, 4→5, 6→5
```

| Bước | Cạnh | `cand` | `best[v]` cũ | Kết quả |
|---|---|---|---|---|
| 1 | 2→0 | (30.0, 150, -1) | — | **UPDATE** |
| 2 | 2→1 | (10.0, 40, -1) | — | **UPDATE** |
| 3 | 0→6 | (30.0, 270, -2) | — | **UPDATE** |
| 4 | 1→3 | (10.0, 50, -2) | — | **UPDATE** |
| 5 | 1→4 | (5.0, 65, -2) | — | **UPDATE** |
| 6 | 3→6 | (10.0, 170, -3) | (30.0, 270, -2) | skip |
| 7 | 4→5 | (5.0, 65, -3) | — | **UPDATE** |
| 8 | 6→5 | (30.0, 270, -3) | (5.0, 65, -3) | **UPDATE** (thắng) |

Truy vết parent từ `t=5` ngược về: `5 ← 6 ← 0 ← 2` → **đường tốt nhất `[2, 0, 6, 5]`**.

**Diễn giải:** đường `2→1→3→6→5` có bottleneck chỉ 10 (vì `1` và `3` cov 10). Đường `2→0→6→5` có bottleneck 30. Bottleneck thắng → chọn đường có cov 30. Đúng như kỳ vọng.

### 12.4. Áp dụng kết quả

```text
RESOLVE(ug, sb):
    nếu sb.nodes không ⊆ ug.unitigs: return False

    best = CHỌN-ĐƯỜNG-TỐT-NHẤT(ug, sb)
    nếu best == None hoặc |best| < 2: return False

    kept       = tập(best)
    kept_edges = {(best[i], best[i+1]) cho mỗi i}
    removed    = [u trong sb.interior mà u không trong kept]

    # ── (a) dồn coverage của đỉnh bị bỏ sang đỉnh giữa được giữ ──
    kept_interior = best[1:-1]
    nếu removed không rỗng và kept_interior không rỗng:
        bonus = round(tổng cov(removed))
        nếu bonus > 0:
            với mỗi u trong kept_interior:
                ut.kmer_counts = [c + bonus cho mỗi c trong ut.kmer_counts]

    # ── (b) xoá "cạnh tắt" ──
    # u→v mà cả u,v đều trên best nhưng KHÔNG liền nhau trên best
    với mỗi u trong best[:-1]:
        với mỗi v trong succs(u):
            nếu v trong kept và (u,v) không trong kept_edges:
                XOÁ-CẠNH(u, v)

    # ── (c) xoá mọi đỉnh giữa không nằm trên best ──
    với mỗi u trong removed:
        XOÁ-UNITIG(u)

    return True
```

### 12.5. Ví dụ chạy thật có cạnh tắt

Đồ thị `{0:{1,2,3}, 1:{2}, 2:{3}, 3:{}}` — "diamond có cạnh tắt" (`0→3` bỏ qua cả 2 nhánh):

```
Trước: edges = {0: [1, 2, 3], 1: [2], 2: [3]}
       superbubble: (0, 3, interior=[1,2])
       best path: [0, 3]

Sau:   edges = {0: [3]}
       unitigs còn: [0, 3]          ← xoá 1 và 2
```

`RESOLVE` giữ đường `0→3` (cạnh tắt) và xoá cả hai nhánh thật `1`, `2`. Đây là hành vi **đúng theo code** nhưng có một hệ quả đáng lo — xem §17.

### 12.6. Vì sao phải dồn coverage

Sau khi chọn 1 alen, alen kia bị xoá. Nếu **không** dồn coverage, đoạn giữ lại trông "phủ thấp" hơn thực tế → vòng `REMOVE-TIPS` sau đó có thể xoá nhầm nó. Đây là chi tiết nhỏ nhưng là mấu chốt khiến assembler **không tự phá kết quả của chính nó**.

---

<a id="13"></a>
## 13. `SIMPLIFY` — bộ điều phối Mode A/B/C

📁 `assembler/simplify.py:30`

### Ba chế độ

| Mode | Các bước chạy | Mục đích thực nghiệm |
|---|---|---|
| **A** | `REMOVE-TIPS` | Chỉ dọn nhánh cụt — **giữ nguyên** mọi bong bóng |
| **B** | A + `SIMPLE-BUBBLES` + `TOUR-BUS-LITE` | Dọn bong bóng nhưng **không** đụng superbubble |
| **C** | B + `RESOLVE-SUPERBUBBLES` | Đầy đủ |

Đây là **thí nghiệm có đối chứng**: mỗi mode bật thêm một tầng, để đo xem tầng đó đóng góp bao nhiêu.

### Mã giả

```text
SIMPLIFY(ug, mode="C", max_rounds=5, ...):
    stats = SimplifyStats(mode)
    mode  = mode.upper()
    nếu mode không trong {"A","B","C"}: raise ValueError

    với rnd = 1 .. max_rounds:
        stats.rounds = rnd
        changed = 0

        # ── luôn chạy ──
        t = REMOVE-TIPS(ug, max_tip_len)
        stats.tips_removed += t;   changed += t

        # ── Mode B và C ──
        nếu mode trong {"B","C"}:
            sb = SIMPLE-BUBBLES(ug, max_len, min_identity)
            stats.simple_bubbles_popped += sb;  changed += sb

            tb = TOUR-BUS-LITE(ug, max_len, min_identity)
            stats.tour_bus_collapsed += tb;     changed += tb

        # ── chỉ Mode C ──
        nếu mode == "C":
            sp = RESOLVE-SUPERBUBBLES(ug, max_nodes)
            stats.superbubbles_resolved += sp;  changed += sp

        # ── HÀN LẠI ──
        ug = RECOMPACT(ug)

        nếu changed == 0: dừng          # điểm bất động

    trả về (ug, stats)
```

### Vì sao cần nhiều vòng

Mỗi bước có thể **mở đường** cho bước khác:

```
xoá 1 tip  →  2 unitig nối liền  →  recompact gộp chúng
           →  xuất hiện bong bóng MỚI mà trước đó bị tip che khuất
           →  vòng sau mới thấy và xử lý
```

Vòng lặp dừng khi **không còn gì thay đổi** (điểm bất động).

### `RESOLVE-SUPERBUBBLES` — giải từ trong ra ngoài

📁 `assembler/superbubble.py:210`

```text
RESOLVE-SUPERBUBBLES(ug, max_nodes=128, max_iters=200):
    resolved = 0
    lặp tối đa max_iters:
        sbs = SUPER-BUBBLES(ug) lọc |nodes| <= max_nodes
        nếu sbs rỗng: dừng

        # sắp TĂNG dần: cái NHỎ NHẤT (trong cùng) lên đầu
        sbs.sort(tăng dần theo (|nodes|, entrance, exit))

        giải_được = False
        với mỗi sb trong sbs:
            nếu RESOLVE(ug, sb):
                resolved += 1
                giải_được = True
                break              # ★ giải 1 cái rồi QUÉT LẠI từ đầu
        nếu !giải_được: dừng

    trả về resolved
```

**Vì sao giải từ trong ra ngoài?** Superbubble có thể lồng nhau. Nếu giải cái ngoài trước, có thể chọn sai vì cái trong còn rối. Giải cái nhỏ nhất trước → cấu trúc bên trong đã sạch khi xét cái lớn.

**Vì sao `break` sau mỗi lần giải?** Vì `RESOLVE` **thay đổi đồ thị** → danh sách `sbs` cũ đã lỗi thời → phải detect lại. `max_iters=200` là chặn trên an toàn.

**Vì sao có `max_nodes=128`?** Một superbubble khổng lồ (hàng nghìn đỉnh) sẽ làm DP chậm và kết quả không đáng tin. Bỏ qua chúng.

### Vết chạy thật trên dữ liệu benchmark (Mode C)

```
start: 6,378 unitig

round 1: tips=1,164  simple=16  tourbus=1,216  superbubbles=48
         → trước recompact: 3,604 unitig
         → sau   recompact:   204 unitig        ← hàn mạnh

round 2: tips=8      simple=0   tourbus=0      superbubbles=4
         → trước recompact:   180 unitig
         → sau   recompact:   154 unitig

round 3: tips=0      simple=0   tourbus=0      superbubbles=0
         → hội tụ, dừng
```

**Đọc bảng này:** 6,378 → 154 unitig (giảm 41 lần). `TOUR-BUS-LITE` làm việc nặng nhất (1,216 lần), `REMOVE-TIPS` đứng thứ hai (1,172 tips), `RESOLVE` chỉ 52 lần.

---

<a id="14"></a>
## 14. `EXPORT-FASTA` + N50

📁 `assembler/simplify.py:81` và `assembler/cli.py:15`

### Mã giả

```text
EXPORT-FASTA(ug, path, min_len=0, dedup_rc=True, prefix="ctg", line_width=80):
    candidates = sort(ug.unitigs,
                      giảm dần theo (length, cov, seq))     # contig dài nhất lên đầu)
    seen = {}
    idx = 1

    với mỗi ut trong candidates:
        nếu ut.length < min_len: continue

        nếu dedup_rc:
            rc = REVCOMP(ut.seq)
            nếu ut.seq trong seen HOẶC rc trong seen: continue    # đã có bản kia
            seen += {ut.seq, rc}

        tên = f"{prefix}_{idx}"; idx += 1
        ghi ">{tên} len={len} cov={cov:.2f}"
        ghi chuỗi (xuống dòng mỗi line_width ký tự — chuẩn FASTA)
```

### Vì sao `dedup_rc` lại quan trọng

Vì đồ thị được dựng `double_stranded`, **mỗi contig xuất hiện 2 lần**: một bản xuôi và một bản đảo-bổ-sung. Nếu không dedup, kết quả sẽ **nhân đôi** số contig và tổng base.

Đo thật trên dữ liệu benchmark:

```
Mode A: 4,178 unitig  →  2,089 contig xuất ra     (≈ một nửa)
```

Đúng xấp xỉ một nửa — đó là dấu hiệu dedup hoạt động đúng.

### `COMPUTE-N50`

```text
COMPUTE-N50(lengths):
    nếu lengths rỗng: return 0
    s = sort(lengths, GIẢM dần)
    half = tổng(s) / 2
    acc = 0
    với mỗi ln trong s:
        acc += ln
        nếu acc >= half: return ln
    return s[-1]
```

**N50 nghĩa là gì (dễ hiểu):** "một nửa số base nằm trong các contig dài ≥ N50". N50 càng lớn = lắp càng liền mạch.

Ví dụ: `lengths = [100, 90, 10]`, tổng 200, một nửa = 100.

```
acc = 100  (contig 100)  → 100 >= 100  → N50 = 100
```

Ví dụ: `[50, 40, 10]`, tổng 100, một nửa = 50.

```
acc = 50  → 50 >= 50  → N50 = 50
```

---

<a id="15"></a>
## 15. Quy trình benchmark

📁 `bench/run_all.sh`, `bench/simulate.py`, `bench/evaluate.py`

### 15.1. Sinh dữ liệu có đáp án

```text
SIMULATE-DIPLOID(length=12000, snp=0.004, indel=0.001, complex=0.0008):
    hap1 = chuỗi ngẫu nhiên length bp

    # Cấy biến thể dọc hap1, cách nhau 35-65bp
    i = 100; hap2_parts = []; truth = []
    trong khi i < length - 120:
        r = random()
        nếu r < complex:        # 12-24bp: cụm SNP hoặc thay thế lớn
            ...
        ngược lại nếu r < complex+indel:
            chọn DEL (1-5bp) hoặc INS (1-5bp)
        ngược lại nếu r < complex+indel+snp:
            SNP 1bp
        ngược lại: i += 1; continue

        ghi nhận: {pos, ref, alt, context_hap1, context_hap2}
        i = cuối_sự_kiện + random(35..65)

    hap2 = ghép các đoạn nguyên + đoạn đột biến
    trả về (hap1, hap2, truth)

SIMULATE-READS(hap1, hap2, coverage=30, read_len=125, error=0.004):
    # lệch coverage 55/45 để tie-break ổn định (không hoà)
    với mỗi (tên, seq, cov) trong [(hap1, 30*0.55), (hap2, 30*0.45)]:
        n_reads = round(len(seq) * cov / read_len)
        lặp n_reads lần:
            start = random(0, len-read_len)
            frag  = seq[start : start+read_len]
            nếu random() < 0.5: frag = REVCOMP(frag)        # 50% mạch ngược
            gây lỗi: mỗi base, xác suất 0.004 → đổi sang base khác
            ghi read
    xáo trộn toàn bộ reads
```

**Vì sao lệch 55/45?** Nếu hai haplotype có coverage **bằng nhau**, mọi phép "chọn nhánh mạnh hơn" sẽ **hoà** và kết quả phụ thuộc thứ tự duyệt — không tái lập được. Lệch nhẹ làm kết quả **tất định**.

### 15.2. Ba lần lắp ráp + đánh giá

```text
BENCHMARK:
    # Bước 1: sinh dữ liệu
    SIMULATE-DIPLOID() → hap1.fa, hap2.fa, truth_variants.tsv
    SIMULATE-READS()   → reads.fq

    # Bước 2-3: lắp ráp & đánh giá từng mode
    với MODE trong {A, B, C}:
        ctg = MAIN(reads.fq, k=31, mode=MODE)        → ctg_{MODE}.fa
        EVALUATE(ctg, hap1, hap2, truth)             → metrics.tsv

    # Bước 4: vẽ biểu đồ
    PLOTS(metrics.tsv) → benchmark_comparison.svg
```

### 15.3. Các chỉ số đánh giá

```text
COMPUTE-CONTIGUITY(lengths):
    s = sort(lengths, giảm dần)
    total = tổng(s)
    n50 = contig tại mốc 50% tổng base
    n90 = contig tại mốc 90%
    l50 = số contig cần để đạt 50%
    aun = tổng(len²) / total          # "area under Nx curve", càng cao càng liền mạch
    num_contigs, total_bp, min_len, max_len

EVALUATE-GENOME(contigs, ref):
    căn chỉnh contig lên ref (minimap2 hoặc fallback Python)
    ref_coverage = số base ref được phủ / tổng base ref
    identity     = tổng matches / tổng aligned length

EVALUATE-VARIANTS(truth, contigs):
    searchable = contigs + [REVCOMP(c) cho mỗi c]        # tìm cả 2 mạch
    với mỗi biến thể v:
        hap1_thấy = context_hap1(v) là CHUỖI CON của bất kỳ searchable
        hap2_thấy = tương tự
    recall = số biến thể mà (hap1_thấy HOẶC hap2_thấy) / tổng
```

**`both_alleles_matched`** là chỉ số thú vị: số locus giữ được **cả hai** alen. Nếu assembler **làm phẳng** superbubble (giữ 1 alen, xoá alen kia) thì chỉ số này sẽ thấp — đúng như bản chất Mode C.

### 15.4. Fallback aligner (khi không có minimap2)

📁 `bench/evaluate.py:110`

```text
ALIGN-PYTHON-FALLBACK(ref_seqs, contig_seqs, seed_k=21):
    # 1. Lập chỉ mục các seed 21-mer của ref → vị trí
    ref_index[rname][kmer] = [vị trí...]

    # 2. Với mỗi contig
    với mỗi cname, cseq:
        với mỗi strand trong {+,-}:
            # 3. Neo seed, nhóm theo ĐƯỜNG CHÉO (tpos - qpos)
            diag_hits = {}
            với qpos bước seed_k/2:
                với tpos trong ref_index[kmer]:
                    bucket = round((tpos-qpos) / 8) * 8        # dung sai ±8bp
                    diag_hits[bucket].append((qpos, tpos))

            # 4. Chọn cụm đường chéo MẠNH NHẤT
            best = cụm nhiều hit nhất
            qmin..qmax, tmin..tmax = hộp bao của cụm

            # 5. Mở rộng 2 đầu khi base khớp
            trong khi base 2 bên khớp: mở rộng

            # 6. Ghi nhận "match" (★ xem cạm bẫy §17)
            matches = max(|cụm|*step + seed_k, int(0.95 * min(span_q, span_t)))
```

Đây là **xấp xỉ thô**, không phải căn chỉnh thật. Nó đủ để chạy benchmark trên máy không cài minimap2, nhưng số liệu `identity` của nó **không đáng tin** — xem §17.

---

<a id="16"></a>
## 16. Kết quả thật & cách đọc

Dữ liệu: `hap1` 12,000bp, `hap2` 11,981bp, **2,878 reads**, `k=31`, coverage 30×.

### 16.1. Thống kê thô (từ `bench/out/metrics.tsv`)

| Mode | Contig | Tổng bp | N50 | Max len | Tips xoá | Simple | Tour-bus | Superbubble |
|---|---|---|---|---|---|---|---|---|
| **A** | 2,089 | 98,274 | 53 | 151 | 1,168 | 0 | 0 | 0 |
| **B** | 250 | 23,088 | 78 | 1,122 | 1,172 | 16 | 1,216 | 0 |
| **C** | **77** | 15,725 | **462** | **1,686** | 1,172 | 16 | 1,216 | **52** |

### 16.2. Phân bố độ dài contig

| Mode | median | số contig ≥ 200bp | tổng bp trong contig ≥ 200bp |
|---|---|---|---|
| A | 43 | 0 | 0 |
| B | 61 | 17 | 7,562 |
| C | 71 | **18** | **11,229** |

### 16.3. Chất lượng lắp ráp

| Mode | Variant recall | Cả 2 alen giữ được |
|---|---|---|
| A | 75.9% | **14** |
| B | 88.9% | 10 |
| C | **96.3%** | 1 |

### 16.4. Cách đọc — quan trọng hơn con số

Đây **không phải** "C tốt hơn A". Đây là **đánh đổi có chủ đích**:

| | Mode A | Mode C |
|---|---|---|
| Tính cách | "Bảo tàng" — giữ hết | "Biên tập viên" — gọn, mạch lạc |
| Contig | 2,089 mảnh vụn | 77 mảnh dài |
| N50 | 53 (vụn) | 462 (gấp 8.7×) |
| Đa dạng alen | Giữ 14 locus dị hợp | Chỉ còn 1 |
| Recall biến thể | 75.9% | 96.3% |

**Vì sao recall của A thấp hơn dù giữ nhiều hơn?** Không phải vì contig quá ngắn — tôi đã kiểm tra và **giả thuyết đó sai** (chỉ 1/13 biến thể bị miss vì lý do đó). Nguyên nhân thật: **ngữ cảnh biến thể bị chia cắt giữa 2 contig**.

Cụ thể: `EVALUATE-VARIANTS` đòi **toàn bộ** `hap1_context` (41bp) hoặc `hap2_context` phải là chuỗi con của **một** contig. Với 13 biến thể bị miss ở Mode A, **11 biến thể** có 20bp bên trái nằm ở contig này và 20bp bên phải nằm ở contig khác — vì Mode A **không giải bong bóng**, nên mỗi bong bóng là một chỗ "đứt gãy" thật trong đồ thị, và contig dừng ở đó.

Kiểm chứng cụ thể với một SNP bị miss:

```
context : TCAAAAATCCACACTGATTA[A]TAAGGATCAACCCGGGTAGT
                             ↑ vị trí biến thể (index 20)

left20  "TCAAAAATCCACACTGATTA"  → có trong 7 contig
right20 "TAAGGATCAACCCGGGTAGT"  → có trong 8 contig
giao nhau: KHÔNG có contig nào chứa cả hai
```

Nên bài học đúng là: **giữ hai alen của một locus trong hai contig khác nhau thì bộ đánh giá không tính là "giữ"**. Bộ đánh giá đòi cả cụm liền mạch, không chấp nhận hai mảnh rời.

*(Ghi chú phụ: 2/13 miss còn lại vẫn chưa phân loại được rõ — có thể do lỗi base trong reads tạo k-mer nhiễu. Không ảnh hưởng kết luận.)*

**Vì sao C chỉ giữ 1 locus dị hợp?** Vì mỗi superbubble được giải **độc lập**, luôn chọn nhánh coverage cao hơn. Hệ quả: tại mỗi locus dị hợp chỉ còn 1 alen. Nếu mục tiêu là **phát hiện dị hợp**, Mode C là lựa chọn **sai**.

### 16.5. Phát hiện thú vị: contig của Mode C là "khảm"

Tôi quét từng cửa sổ 50bp của contig dài nhất Mode C (`ctg_1`, 1,686bp):

```
h1 h1 h1 h1 h1 h1 h1 | h2 h2 h2 | h1 h1 ...
```

(66 cửa sổ 50bp bước 25bp: 7 cửa sổ khớp `hap1` → 3 cửa sổ khớp `hap2` → 56 cửa sổ còn lại khớp `hap1`.)

Nghĩa là: contig này **bắt đầu khớp hap1**, chuyển sang **khớp hap2** trong ~75bp, rồi quay lại **khớp hap1** suốt phần còn lại.

**Đây là hệ quả trực tiếp và đúng của thiết kế:** mỗi superbubble được giải riêng, có thể chọn alen của hap1 ở bubble này và alen của hap2 ở bubble kia. Nên contig "khảm" là **hành vi dự kiến**, không phải lỗi — nhưng cần biết để không diễn giải sai kết quả như "contig này là hap1".

### 16.6. Thời gian chạy

```
count_kmers        : 0.24s
build + compact    : 0.43s
find_superbubbles  : 0.01s   (tìm được 10 superbubble)
simplify Mode B    : 0.59s
simplify Mode C    : 0.63s
```

Rất nhanh vì dữ liệu nhỏ (12kb). Đừng suy ra hiệu năng cho genome thật (3Gb) từ con số này — xem §17.

---

<a id="17"></a>
## 17. Cạm bẫy đã kiểm chứng

Đây là phần **README không có**. Tất cả đều được xác minh bằng cách chạy code.

### 17.1. `RESOLVE` **luôn** chọn cạnh tắt `s→t` — bất kể coverage

**Đây là điểm nghiêm trọng nhất.** Trong `_best_dag_path`:

```python
best_score[s] = (float("inf"), 0, 0)     # ← entrance có bottleneck = +∞
```

Khi có cạnh trực tiếp `s→t`, ứng viên là `(inf, 0, -1)`. Khi đi qua đỉnh giữa, ứng viên là `(min(inf, cov(v)), ..., -1)` = `(cov(v), ..., -1)` — **luôn hữu hạn**.

Vì `inf > cov(v)` với mọi `v`, **cạnh tắt luôn thắng**.

Kiểm chứng: tôi cố tình đặt `cov(entrance) = 1` và toàn bộ đỉnh giữa `cov = 100`:

```
unitig covs: {0: 1.0, 1: 10.0, 2: 10.0, 3: 10.0}
best path = [0, 3]        ← vẫn chọn cạnh tắt, dù đường thật cov cao hơn
```

**Hệ quả thực tế:** nếu đồ thị có cạnh trực tiếp `s→t` (một k-mer tình cờ bắc cầu), `RESOLVE` sẽ **xoá toàn bộ đường thật** và nối thẳng entrance với exit. Kiểm chứng:

```
trước: edges = {0: [1, 2, 3], 1: [2], 2: [3]}
sau  : edges = {0: [3]}

unitig 1 và 2 (hai nhánh thật, cov 30) bị XOÁ HOÀN TOÀN
chỉ còn 0 → 3 (cạnh tắt)
```

Test hiện tại không bắt được vì chúng chỉ kiểm tra "giải được hay không" (`assertGreaterEqual(resolved, 1)`), không kiểm tra "chọn đúng đường nào".

**Khắc phục gợi ý:** loại cạnh tắt trực tiếp `s→t` khỏi `sub_adj` **trước khi** chạy DP (để nó không thể thắng bằng `b_cov = ∞`); hoặc khi tính `cand` cho `v == t` mà `u == s`, dùng `b_cov` của đỉnh kế tiếp thay vì `∞`.

Lưu ý: bước (b) của `RESOLVE` **không** cứu được trường hợp này — nó chỉ xoá cạnh **không nằm trên** `best_path`, mà cạnh tắt đã nằm trên `best_path` nên được giữ nguyên.

### 17.2. `DỒN-COVERAGE` làm phồng `total_weight`

```python
ut.kmer_counts = [c + bonus for c in ut.kmer_counts]     # cộng bonus vào MỌI k-mer
```

Với unitig 5 k-mer, `bonus = 10`: `[25]*5 → [35]*5`. Tổng weight tăng `50`, không phải `10`.

`cov` (trung bình) vẫn đúng ý đồ (25→35), nhưng `total_weight` — dùng trong `_path_support` và DP — bị **phóng đại theo độ dài unitig**. Unitig càng dài, "sức nặng" càng bị thổi phồng. Với superbubble có nhiều nhánh dài ngắn khác nhau, tiêu chí thứ hai (`tổng_weight`) trở nên thiên vị nhánh dài.

### 17.3. `TOUR-BUS-LITE` mới là "người làm việc chính", không phải superbubble

```
Mode C: tourbus = 1,216  vs  superbubbles = 52
```

**23× nhiều hơn.** Vì `tour_bus_lite` chạy **trước** `resolve_superbubbles` trong mỗi vòng. Nó "ăn" hầu hết bong bóng mà superbubble sẽ tìm thấy. `RESOLVE` chỉ nhận phần thừa: bong bóng quá `max_len`, hoặc cặp nhánh có identity < 0.78 nhưng topology là superbubble thật.

Hệ quả khi đọc kết quả: **đừng quy công** cải thiện N50/contig cho thuật toán superbubble. Phần lớn là nhờ tour-bus.

### 17.4. Số liệu `identity` trong `metrics.tsv` **không đáng tin**

Hai lý do, cả hai đều trong `_align_python_fallback`:

**(a) Sàn identity 0.95 cứng:**

```python
matches = max(matches, int(0.95 * min(qmax - qmin, tmax - tmin)))
```

Nghĩa là `identity = matches / alen` **luôn ≥ 0.95** với mọi contig được đặt. Kiểm chứng: một contig 1,246bp không khớp chính xác hap1 ở đâu vẫn cho `matches/alen = 1.0`.

Kết quả trong `metrics.tsv`: `hap1_identity` = 0.9749 / 0.9817 / 0.9852 — **tất cả đều quanh 0.97-0.99**, bất kể chất lượng thật.

**(b) Fallback ép mọi contig vào một chỗ:** nó chọn "cụm đường chéo mạnh nhất" và mở rộng, nên contig khảm/không khớp vẫn được báo là "phủ".

**Cách đo lại cho đúng:** dùng minimap2 thật, hoặc đo trực tiếp bằng so khớp chịu lỗi. Tôi đo lại bằng cửa sổ trượt 100bp, ngưỡng ≤5% mismatch (xử lý được contig khảm):

| Mode | hap1 cov (đo lại) | hap2 cov (đo lại) |
|---|---|---|
| C | **95.1%** | **94.9%** |

So với `metrics.tsv` báo `hap1_coverage = 96.28%` / `hap2_coverage = 97.71%` — khá gần, nên **chỉ số coverage tương đối ổn**, nhưng `identity` thì vô nghĩa.

Lưu ý: phép đo cửa sổ 100bp **phạt Mode A oan** (contig median chỉ 43bp, không đủ 100bp) → đừng dùng nó để so Mode A.

### 17.5. `--min-count 1` mặc định giữ toàn bộ k-mer lỗi

```
round 1: xoá 1,164 tips
```

Đó là 1,164 nhánh cụt — phần lớn là lỗi giải trình tự (error rate 0.004 × 2,878 reads). Chạy thật sẽ nên dùng `--min-count 2` hoặc `3`. Repo để mặc định 1 có lẽ để **thể hiện rõ** tác dụng của `REMOVE-TIPS`.

### 17.6. Nhánh `if u in visited` trong `FIND-EXIT` là code chết

38,241 lần gọi → **0 lần** chạm nhánh này. Không sai, chỉ là không bao giờ xảy ra. Nếu đang đọc code để hiểu thuật toán, có thể bỏ qua nó.

### 17.7. `REMOVE-TIPS` không bao giờ xoá unitig vòng tự nối

Unitig vòng có `indeg = outdeg = 1` → không khớp case nào (cần `0,0` hoặc `outdeg=0` hoặc `indeg=0`). Đúng về mặt sinh học (giữ plasmid), nhưng nếu có **vòng lỗi** (vòng do k-mer lặp), nó sẽ **tồn tại mãi** và không có cơ chế nào khác xoá nó.

### 17.8. `SIMPLE-BUBBLES` và `TOUR-BUS-LITE` đo "độ giống" khác nhau

Cùng một cặp nhánh:

```
SIMPLE-BUBBLES: so riêng nhánh          → 0.667  → thất bại (ngưỡng 0.7)
TOUR-BUS-LITE : so cả đường + sườn chung → 0.828  → thành công (ngưỡng 0.78)
```

Vì mẫu số lớn hơn (29bp thay vì 15bp). Đây là lý do **tour-bus mạnh hơn hẳn** — không chỉ vì Dijkstra, mà vì **cách tính identity có lợi hơn**.

### 17.9. Hai tham số `min_identity` khác nhau nhưng cùng tên

- `SIMPLE-BUBBLES`: `min_identity = 0.7`
- `TOUR-BUS-LITE`: `min_identity = 0.78`
- `SIMPLIFY` truyền `min_identity = 0.75` cho **cả hai**

Nghĩa là **giá trị mặc định của hàm không bao giờ được dùng** khi gọi qua `SIMPLIFY` — cả hai đều nhận 0.75. Nếu gọi trực tiếp thì khác. Dễ gây nhầm khi so sánh hành vi.

### 17.10. Không có bước sửa lỗi read (error correction)

Pipeline đi thẳng `reads → k-mer → đồ thị`. Không có bước nào sửa lỗi trước khi đếm. Đây là lý do `REMOVE-TIPS` phải làm việc nặng (1,164 tips). Assembler thật (SPAdes, Velvet) có bước correction riêng.

### 17.11. Không hỗ trợ genome lớn

- Toàn bộ trong RAM (dict Python) → 3Gb genome cần hàng chục GB RAM.
- `find_superbubbles` gọi `FIND-EXIT` cho **mọi** đỉnh có `outdeg ≥ 2` → `O(V·(V+E))` trường hợp xấu.
- `SIMPLE-BUBBLES` gọi `LEVENSHTEIN` **bình phương** trên các cặp nhánh.
- `TOUR-BUS-LITE` gọi Dijkstra từ **mỗi** đỉnh phân nhánh.

Với 12kb thì 0.6s. Với 3Gb, ước tính không khả thi. Đây là **công cụ nghiên cứu/tham chiếu**, không phải assembler production.

---

<a id="18"></a>
## 18. Bảng độ phức tạp

Ký hiệu: `V` = số đỉnh, `E` = số cạnh, `L` = tổng base của reads, `B` = số đỉnh phân nhánh.

| Thuật toán | Độ phức tạp | Ghi chú |
|---|---|---|
| `COUNT-KMERS` | `O(L)` | mỗi base sinh 1 k-mer |
| `BUILD-GRAPH` | `O(K)` | `K` = số k-mer khác nhau |
| `COMPACT-UNITIGS` | `O(V log V + E)` | sort đỉnh + đi mỗi cạnh 1 lần |
| `UNITIGS-TO-KMERS` | `O(số k-mer)` | |
| `RECOMPACT` | `O(V log V + E)` | = build + compact |
| `REMOVE-TIPS` | `O(20 · (V+E))` | tối đa 20 vòng |
| `SIMPLE-BUBBLES` | `O(R · (V+E) + C · D)` | `R` = số vòng, `C` = số cặp so sánh, `D` = chi phí Levenshtein |
| `TOUR-BUS-LITE` | `O(R · B · (V log V + E))` | Dijkstra **có chặn** 64 đỉnh mỗi lần |
| `FIND-EXIT(s)` | `O(V+E)` | mỗi đỉnh mở tối đa 1 lần |
| `SUPER-BUBBLES` | `O(V · (V+E))` | gọi `FIND-EXIT` cho mọi `s` |
| `RESOLVE` | `O(V+E)` | Kahn + DP tuyến tính |
| `RESOLVE-SUPERBUBBLES` | `O(200 · V · (V+E))` | chặn trên `max_iters` |
| `EXPORT-FASTA` | `O(V log V + tổng_base)` | sort + ghi |
| `SIMPLIFY` | `O(5 · tổng các bước trên)` | chặn trên `max_rounds` |

**Điểm nghẽn thực tế** khi scale: `SUPER-BUBBLES` (`O(V²)`) và `SIMPLE-BUBBLES` (Levenshtein bình phương).

---

## Tóm tắt một trang

```text
reads
  │
  ├─ COUNT-KMERS      cắt reads thành k-mer, đếm số lần, gộp 2 mạch (canonical)
  │
  ├─ BUILD-GRAPH      mỗi k-mer = 1 cạnh nối (k-1)-mer trước → (k-1)-mer sau
  │
  ├─ COMPACT-UNITIGS  nén đoạn thẳng không phân nhánh thành 1 unitig
  │                   (+ xử lý riêng vòng tròn cô lập)
  │
  └─ LẶP (tối đa 5 vòng):
        ├─ REMOVE-TIPS       xoá nhánh cụt ngắn + cov thấp
        ├─ SIMPLE-BUBBLES    pop 2 nhánh thẳng song song (so riêng nhánh)
        ├─ TOUR-BUS-LITE     Dijkstra có chặn, bắt 2 đường hội tụ (so cả đường)
        ├─ RESOLVE-SUPERBUBBLES  tìm cổ chai s→t, chọn đường bottleneck cao nhất
        └─ RECOMPACT         bung ra k-mer rồi nén lại (HÀN các đoạn vừa nối được)
     dừng khi không còn thay đổi
  │
  └─ EXPORT-FASTA     sắp theo độ dài, dedup 2 mạch, ghi FASTA
```

### Ba thuật toán đáng học nhất

1. **`COMPACT-UNITIGS`** — nén đường đi; điểm dễ bỏ sót nhất là **vòng tròn cô lập** (cần Pha 2 riêng, nếu không sẽ mất hoàn toàn).
2. **`FIND-EXIT`** — mẹo "chỉ mở đỉnh khi đủ *tất cả* cạnh vào" khiến điều kiện "khép kín" tự thoả mãn, không cần BFS kiểm tra riêng; "chỉ còn 1 đỉnh trong queue" chính là đỉnh hội tụ `t`.
3. **`RESOLVE`** — DP trên topo với bộ ba `(bottleneck_cov, tổng_weight, -độ_dài)`: chọn đường mà **điểm yếu nhất vẫn khoẻ**, không phải đường có trung bình cao.

### Ba điều cần nhớ trước khi dùng kết quả

1. **`identity` trong `metrics.tsv` vô nghĩa** — fallback aligner có sàn 0.95 cứng (§17.4).
2. **`TOUR-BUS-LITE` mới là người làm việc chính**, không phải superbubble (§17.3).
3. **Contig có thể "khảm"** — mỗi bubble chọn alen riêng, nên một contig có thể là hap1 ở đoạn này, hap2 ở đoạn kia (§16.5).

---

*Tài liệu tham chiếu code: `assembler/*.py`, `tests/*.py`, `bench/*.py`. Mọi con số đã kiểm chứng bằng cách chạy code trong repo.*
