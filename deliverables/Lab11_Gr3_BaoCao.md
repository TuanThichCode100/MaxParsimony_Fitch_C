# BÁO CÁO THỰC HÀNH LAB11 – MAXIMUM PARSIMONY VÀ THUẬT TOÁN FITCH

**Học phần:** MAT3390 – Nhập môn Tin sinh học  
**Hướng thực hành:** Hướng C – Ứng dụng tương tác minh họa thuật toán (*Fitch Parsimony Studio*)  
**Nhóm thực hiện:** Nhóm **Gr3** (3 thành viên)  
**Kho lưu trữ GitHub:** <https://github.com/TuanThichCode100/MaxParsimony_Fitch_C>  
**Link Demo GitHub Pages:** <https://tuanthichcode100.github.io/MaxParsimony_Fitch_C/>

---

## 1. Đặt vấn đề & Khung 6 câu hỏi kiểm soát

### 1.1. Tóm tắt đề bài (Khung 6 câu hỏi – Slide 04)
1. **Câu hỏi sinh học:** Trên bộ dữ liệu chuẩn (`D1–D3`) và bộ dữ liệu thực tế từ NCBI gồm 6 chủng Coronavirus ở vùng gene Spike (`D4`: Wuhan-Hu-1, Alpha, Delta, Omicron, RaTG13, SARS-CoV), topology cây tiến hóa nào cần ít bước thay thế nucleotide nhất theo tiêu chuẩn **Maximum Parsimony (MP)**; các trạng thái tổ tiên giả định có duy nhất hay hòa; và việc chọn chính sách xử lý khoảng trống (`gap`) tác động như thế nào đến điểm parsimony và cây tối ưu?
2. **Dữ liệu vào:** Bảng gióng cột $n \times m$ định dạng FASTA hoặc `NHÃN CHUỖI`, cùng tập cây ứng viên dạng Newick (có hoặc không có độ dài nhánh).
3. **Chất lượng / Policy:**
   - Cây bắt buộc là **cây nhị phân có gốc** (2 con mỗi nút trong); độ dài nhánh chỉ đọc cú pháp và bỏ qua khi tính điểm; không tự sửa dữ liệu lỗi mà báo lỗi có mã (`TOO_FEW_SEQUENCES`, `BAD_LABEL`, `EMPTY_SEQUENCE`, `INVALID_SYMBOL`, `UNEQUAL_LENGTH`, `BAD_SITE`, `BAD_NEWICK`, `NOT_BINARY`, `BAD_NODE_NAME`, `LEAF_MISMATCH`).
   - Hỗ trợ chuyển đổi minh bạch 3 chính sách gap: `STRICT_ACGT` (mặc định Lab11), `DROP_GAPS` (loại mọi cột có `-`), và `GAP_AS_5TH` (coi `-` là trạng thái thứ 5).
   - Quy tắc hòa trạng thái: `A < C < G < T (< -)`. Gốc chọn `min(S_root)`; nút con giữ `a(cha)` nếu `a(cha) ∈ S_v`, ngược lại chọn `min(S_v)` (đảm bảo luôn tối ưu, tránh bẫy chọn ngẫu nhiên của giáo trình LSV tr.117).
   - Quy tắc hòa giữa các cây: trả về mọi cây đạt $P_{\min}$, sắp theo tên tăng dần.
4. **Mô hình / Thuật toán:** Chi phí thay thế đồng nhất 0/1; giải từng vị trí bằng **thuật toán Fitch 2 bước** ($O(n)$ mỗi vị trí, $O(n \cdot m)$ toàn bộ alignment).
5. **Kết quả / Kiểm thử:** Bất biến `số cạnh thay đổi ở Bước 2 = điểm Bước 1`, `đổi gốc không đổi điểm P(T)`, đối chiếu khớp 100% giữa chạy tay ↔ `fitch_core.py` ↔ `Sankoff (0/1)` ↔ `Biopython ParsimonyScorer`.
6. **Diễn giải & Giới hạn:** Cây MP tối ưu chỉ mang tính tương đối trên tập cây đã xét, chịu ảnh hưởng của homoplasy, tie policy, gap policy và không đồng nghĩa với "lịch sử tiến hóa thật".

---

## 2. Chạy tay thuật toán Fitch: Vị trí 5 trên T1 (D1)

Xét dữ liệu chuẩn **D1** tại **vị trí 5** (đánh số 1-based; mẫu vị trí theo thứ tự nhãn `A < B < C < D < E`):

$$\text{Lá}: \quad A = \text{C}, \quad B = \text{A}, \quad C = \text{A}, \quad D = \text{C}, \quad E = \text{C}$$

Cây ứng viên **T1**: `((A:0.10,B:0.20)X:0.30,(C:0.25,(D:0.05,E:0.15)W:0.10)Y:0.20)R;`

### 2.1. Bước 1: Duyệt hậu thứ tự (`A, B, X, C, D, E, W, Y, R`)

| Thứ tự | Nút $v$ | Hai con $(x, y)$ | Tập con $(S_x, S_y)$ | $S_x \cap S_y$ | Phép toán | $S_v$ | Cộng điểm | Tổng tích lũy |
|---|---|---|---|---|---|---|---|---|
| 1–2 | Lá $A, B$ | — | — | — | Khởi tạo lá | $\{C\}, \{A\}$ | 0 | 0 |
| 3 | **$X$** | $(A, B)$ | $\{C\}, \{A\}$ | $\varnothing$ | **Hợp ($\cup$)** | **$\{A, C\}$** | **+1** | 1 |
| 4–6 | Lá $C, D, E$ | — | — | — | Khởi tạo lá | $\{A\}, \{C\}, \{C\}$ | 0 | 1 |
| 7 | **$W$** | $(D, E)$ | $\{C\}, \{C\}$ | $\{C\}$ | **Giao ($\cap$)** | **$\{C\}$** | 0 | 1 |
| 8 | **$Y$** | $(C, W)$ | $\{A\}, \{C\}$ | $\varnothing$ | **Hợp ($\cup$)** | **$\{A, C\}$** | **+1** | 2 |
| 9 | **$R$ (Gốc)** | $(X, Y)$ | $\{A, C\}, \{A, C\}$ | $\{A, C\}$ | **Giao ($\cap$)** | **$\{A, C\}$** | 0 | **2** |

*Kết luận Bước 1:* Điểm parsimony tại vị trí 5 trên `T1` là **$P_5(T1) = 2$** (do 2 lần lấy hợp tại nút `X` và nút `Y`), khớp hoàn toàn với giá trị neo §4.2.

### 2.2. Bước 2: Duyệt tiền thứ tự (`R, X, A, B, Y, C, W, D, E`) & Trường hợp hòa

Vì $S_R = \{A, C\}$ có 2 trạng thái đồng tối ưu, tồn tại **2 cách gán tổ tiên hợp lệ** đều cho đúng **2 cạnh đổi**:

| Nút $v$ | $S_v$ | **Phương án 1 (Mặc định `A < C < G < T`: Gốc $R=A$)** | **Phương án 2 (Đổi gốc hòa: Gốc $R=C$)** |
|---|---|---|---|
| **$R$** | $\{A, C\}$ | $a(R) = \mathbf{A}$ (min) | $a(R) = \mathbf{C}$ (hòa) |
| **$X$** | $\{A, C\}$ | $a(R)=A \in S_X \Rightarrow a(X) = \mathbf{A}$ (giữ cha) | $a(R)=C \in S_X \Rightarrow a(X) = \mathbf{C}$ (giữ cha) |
| $A, B$ | $\{C\}, \{A\}$ | $X \to A$ đổi ($A \to C$); $X \to B$ giữ ($A$) | $X \to A$ giữ ($C$); $X \to B$ đổi ($C \to A$) |
| **$Y$** | $\{A, C\}$ | $a(R)=A \in S_Y \Rightarrow a(Y) = \mathbf{A}$ (giữ cha) | $a(R)=C \in S_Y \Rightarrow a(Y) = \mathbf{C}$ (giữ cha) |
| $C$ | $\{A\}$ | $Y \to C$ giữ ($A$) | $Y \to C$ đổi ($C \to A$) |
| **$W$** | $\{C\}$ | $a(Y)=A \notin S_W \Rightarrow a(W) = \mathbf{C}$ (**đổi $Y \to W$**) | $a(Y)=C \in S_W \Rightarrow a(W) = \mathbf{C}$ (giữ cha) |
| $D, E$ | $\{C\}, \{C\}$ | Không đổi | Không đổi |
| **Tổng cạnh đổi** | — | **2 cạnh** ($X \to A$, $Y \to W$) | **2 cạnh** ($X \to B$, $Y \to C$) |

---

## 3. Phương pháp & Kiến trúc triển khai

Để đảm bảo tính nhất quán tuyệt đối giữa Notebook học thuật và ứng dụng Web tĩnh deploy trên GitHub Pages, nhóm sử dụng kiến trúc **Single Source of Truth bằng Python thuần thư viện chuẩn (`src/fitch_core.py`)**:

1. **Lõi Python (`src/fitch_core.py`):** Cài đặt không phụ thuộc thư viện ngoài gồm bộ đọc Newick (`parse_newick`, `check_fitch_tree`), bộ kiểm tra dữ liệu và 3 chính sách Gap (`prepare_alignment`), thuật toán Fitch 2 bước ghi vết chi tiết (`fitch_site_trace`, `parsimony_score`, `best_trees`), bộ liệt kê nghiệm hòa tối ưu (`_enumerate_optimal_ties`), bộ vét cạn 15 topology 5 lá (`all_rooted_trees_for_5_taxa`), hàm đối chiếu độc lập **`sankoff_zero_one_score`**, và bộ chấm bài Quiz (`grade_quiz_step`).
2. **Jupyter Notebook (`notebooks/Lab11_Gr3_C.ipynb`):** Nạp `D1–D3` và bộ dữ liệu thật NCBI `D4`, chạy phân tích, vẽ biểu đồ đối chiếu `T1` vs `T3`, chạy kiểm chứng 3 nguồn (`Fitch ↔ Sankoff 0/1 ↔ Biopython ParsimonyScorer`), rồi xuất tự động `data/presets.json` và `deliverables/Lab11_Gr3_TestPack.json`.
3. **Ứng dụng Web tĩnh (`web/` + Pyodide `v0.27.5`):** Khởi động tức thì (`0ms`) từ `data/presets.json`, đồng thời tải ngầm Pyodide + `src/fitch_core.py` để người dùng và giảng viên nhập bất kỳ cây Newick / alignment mới nào trực tiếp trên trình duyệt mà không cần backend. Giao diện gồm 4 tab:
   - *Tab 1:* Minh họa từng bước Hậu thứ tự / Tiền thứ tự trên cây SVG tương tác (`|◀`, `◀ Lùi`, `Tiếp ▶`, `▶|`, `⏯ Tự chạy`) + **Tie-Break Explorer** đặt 2 cách gán hòa song song + xuất Newick gắn nhãn.
   - *Tab 2:* Phân tích toàn bộ alignment, biểu đồ cột so sánh 2 cây (bấm vào cột bất kỳ để nhảy sang vết vị trí đó) và vẽ 2 cây cạnh nhau.
   - *Tab 3 (Mở rộng):* Chế độ **Tự kiểm tra (Quiz Mode)** ẩn tập `S_v` / `a(v)` để người học tự chọn và được lõi Python chấm & giải thích từng nút.
   - *Tab 4:* Bảng kiểm chứng độc lập và trình chạy trực tiếp 5 ca `Lab11_Gr3_TestPack.json` ngay trên trình duyệt.

---

## 4. Kết quả thực nghiệm (D1–D3 & Dữ liệu riêng D4 NCBI)

### 4.1. Bộ dữ liệu chuẩn D1, D2, D3
- **D1 (5 mẫu virus A–E, 20 nt):**
  - Phân loại vị trí (1-based): **5 bảo tồn** (`1,2,3,16,19`), **2 không mang thông tin** (`4,17`), **13 mang thông tin parsimony** (`5–15, 18, 20`). Chặn dưới lý thuyết: $\sum (r_k - 1) = 15$.
  - Điểm 5 cây ứng viên: **`T1 = 19`, `UPGMA = 19`, `T4 = 21`, `T5 = 24`, `T3 = 25`**. Hàm `best_trees` trả về `(19, ['T1', 'UPGMA'])`. Trên `T1`, có $19 - 15 = 4$ bước homoplasy (tại các vị trí `5, 8, 15, 20` đều tốn 2 điểm).
  - Duyệt toàn bộ **15 cây không gốc 5 lá**: `AB|DE` (topology chung của `T1` và `UPGMA`) đạt cực tiểu duy nhất **19**; các topology còn lại phân bố từ `21` đến `28` (`19, 21, 21, 24, 25, 26, 26, 26, 27, 27, 27, 28, 28, 28, 28`).
  - Thử nghiệm đổi gốc trên 4 cây viết khác gốc của cùng cây không gốc `T1` (Slide 12) đều giữ nguyên $P(T) = 19$.
- **D2 (5 chuỗi 8 nt – bài toán UPGMA bị hòa ở Bài 10):**
  - Dù thuật toán khoảng cách UPGMA bị hòa giữa `((A,B),((C,D),E))` và `(((A,C),B),(D,E))`, Fitch chấm cả hai cây UPGMA này đều **5 điểm**, trong khi **`T1 = ((A,B),(C,(D,E)))` đạt cực tiểu duy nhất `4` điểm** (khớp tuyệt đối chặn dưới $\sum(r_k - 1) = 4$, 0 homoplasy) trên toàn bộ 15 cây.
- **D3 (3 ví dụ giáo trình):**
  - **LSV Hình 6.11 (`X1..X4`):** 3 cây lần lượt đạt **`2, 3, 3`** (khớp sách LSV sau hiệu đính theo hình).
  - **Lesk tr.254 (`S1..S4`):** `((S1,S2),(S3,S4))` đạt `4`, hai cây còn lại đạt `6, 6`.
  - **Com&Pev2 Fig. 7.27 (`Chimp, Human, Seal, Whale`):** `((Chimp,Human),(Seal,Whale))` đạt `8`, cây chia tách `((Chimp,Seal),(Human,Whale))` đạt `11`.

### 4.2. Bộ dữ liệu thật D4: 6 chủng Coronavirus vùng Spike (28 nt từ NCBI)
Dữ liệu được truy xuất xác thực từ NCBI Nucleotide (dùng công cụ `ncbi-sequence-fetch`) và gióng theo tọa độ `NC_045512.2` trên 3 khối sinh học đặc trưng của protein Spike:
- **Khối 1 (`nt 21763–21770`, cột 1–8):** Vùng NTD quanh mất đoạn **Δ69–70** (`------` xuất hiện ở cả `Alpha OL461702.1` và `Omicron PP847536.1`, cùng khoảng trống divergence `-----` ở `SARS_CoV NC_004718.3`).
- **Khối 2 (`nt 22991–23000`, cột 9–18):** Vùng RBD quanh đột biến **S477N** (`G→A` ở Omicron) và **T478K** (`C→A` ở Delta, Omicron, cũng có `A` ở RaTG13 & SARS_CoV).
- **Khối 3 (`nt 23060–23069`, cột 19–28):** Vùng RBD quanh đột biến hội tụ **N501Y** (`A→T` xuất hiện độc lập ở `Alpha`, `Omicron` và `SARS_CoV`).

| Chính sách Gap Policy | Số vị trí giữ | Phân loại (`. / u / I`) | Chặn dưới | `T_Alpha_Omicron` | `T_Wuhan_Alpha` | `T_Delta_Omicron` | `T_StarOut` | Cây tối ưu |
|---|---|---|---|---|---|---|---|---|
| `STRICT_ACGT` | — | — | — | Báo lỗi `INVALID_SYMBOL` | Báo lỗi `INVALID_SYMBOL` | Báo lỗi `INVALID_SYMBOL` | Báo lỗi `INVALID_SYMBOL` | Từ chối dữ liệu có `-` |
| **`DROP_GAPS`** | **22** | `15 / 5 / 2` | `8` | **9** | **9** | 10 | 10 | **Hòa: `T_Alpha_Omicron`, `T_Wuhan_Alpha` (= 9)** |
| **`GAP_AS_5TH`** | **28** | `15 / 5 / 8` | `14` | **20** | 26 | 27 | 22 | **Duy nhất: `T_Alpha_Omicron` (= 20)** |

**Nhận xét định lượng:** Khi chuyển từ `DROP_GAPS` sang `GAP_AS_5TH`, kết quả không chỉ tăng tổng điểm từ `9` lên `20` mà còn **phá thế hòa và đổi tập cây tối ưu** (`T_Wuhan_Alpha` bị phạt nặng từ `9` vọt lên `26` so với `20` của `T_Alpha_Omicron`), minh họa trực quan cảnh báo trong Slide 09.

---

## 5. Bảng kiểm chứng độc lập & Kiểm tra chéo

### 5.1. Kiểm chứng trong nhóm (3 nguồn độc lập §4.3)
Toàn bộ 20 cặp `(Dataset × Cây)` trên `D1`, `D2`, `D3` (LSV, Lesk, Com&Pev2) và `D4 (DROP_GAPS)` đều đạt tỷ lệ **khớp 100%** giữa:
1. Chạy tay (đối với `D1` vị trí 5 và các ca neo);
2. Lõi Python **`fitch_core.py`** (và bộ `pytest` 9 test suite gồm 15 cây `D1/D2`, 10 mã lỗi, bất biến Bước 2 & đổi gốc);
3. Thuật toán độc lập **`sankoff_zero_one_score`** (quy hoạch động chi phí 0/1);
4. Thư viện chuẩn **`Biopython 1.86` (`Bio.Phylo.TreeConstruction.ParsimonyScorer`)**.

*Ghi nhận kỹ thuật khi đối chiếu Biopython (§5.2 mục 2):* Hàm `ParsimonyScorer.get_score(tree, aln)` của Biopython gọi `tree.root_at_midpoint()` **tại chỗ**; với các cây Newick không có độ dài nhánh (như `T4`, `T5`, `D2`, `D4`), hàm này phát sinh lỗi `UnboundLocalError: cannot access local variable 'tip1'` vì `depths()` đều bằng `0.0`. Nhóm đã khắc phục bằng cách `copy.deepcopy(tree)` và gán độ dài nhánh giả định `1.0` cho các nhánh `None` trước khi gọi `ParsimonyScorer`, thu được kết quả trùng khớp tuyệt đối trên cả `20/20` phép kiểm chứng và toàn bộ `15 + 15` cây vét cạn.

### 5.2. Gói kiểm thử chéo 5 trường hợp (`Lab11_Gr3_TestPack.json`)

| Mã ca | Phân loại | Đầu vào chính | Kết quả kỳ vọng (đã chạy PASS 5/5 trên Pyodide Web) |
|---|---|---|---|
| `TC01_Anchor_D1_T1` | Neo chuẩn §4.2 | `D1`, `T1`, vị trí 5 | `P(T1) = 19`; vị trí 5 điểm `2`, `S_R={A,C}`, gán mặc định `R=A, X=A, Y=A, W=C` |
| `TC02_Tie_Ancestral_Assignment` | Hòa cách gán | `((a,b)ab,c)root`, `a=A, b=C, c=G` | Điểm `2`; tổng **4** cách gán tối ưu `(A,A), (C,C), (G,A), (G,C)` đều có 2 cạnh đổi |
| `TC03_Tie_Multi_Tree_D2_UPGMA` | Hòa nhiều cây | `D2`, `{T1, UPGMA_Tie1, UPGMA_Tie2}` | `T1 = 4` (tối ưu duy nhất), hai cây UPGMA hòa cùng đạt `5` |
| `TC04_Real_D4_Coronavirus_GapPolicy` | Dữ liệu thật `D4` | `D4` (28 nt), `T_Alpha_Omicron` | `GAP_AS_5TH = 20`, `DROP_GAPS = 9` |
| `TC05_Invalid_Unrooted_Tree_Error` | Cây không hợp lệ | `U1 = (A,B,(C,(D,E)W)Y)X;` trên `D1` | Bắt buộc báo lỗi mã **`NOT_BINARY`**, không tự chỉnh cây |

*(Phần biên bản đối chiếu chéo khi trao đổi trực tiếp với nhóm Hướng A và Hướng B sẽ được ghi nhận ngay sau khi hai nhóm chạy chéo `Lab11_Gr3_TestPack.json`.)*

---

## 6. Diễn giải sinh học & Giới hạn của Maximum Parsimony

1. **Ý nghĩa phân loại vị trí:** Trong `D1`, `5` cột bảo tồn và `2` cột singleton cho cùng một hằng số điểm trên mọi cây ($0$ và $1$); chỉ `13` cột *mang thông tin parsimony* mới phân biệt được `T1 (19)` với `T3 (25)`. Tương tự trên `D4 (DROP_GAPS)`, phần lớn cột bảo tồn (`15/22`) và singleton (`5/22`) không phân tách topology, chỉ **2 cột mang thông tin** (cột `T478K` và cột `N501Y`) quyết định cuộc đua giữa các biến thể SARS-CoV-2.
2. **Nhận diện Homoplasy (tiến hóa hội tụ / song song / đảo ngược):**
   - Trên `D1` (`T1`): chặn dưới $\sum(r_k - 1) = 15$ nhưng $P(T1) = 19$, tức tồn tại **4 bước homoplasy** tại vị trí `5, 8, 15, 20`. Chẳng hạn tại vị trí `20 (A C A A C)`, trạng thái `C` xuất hiện độc lập ở `B` và `E` (song song/hội tụ).
   - Trên `D4` (`DROP_GAPS`): đột biến **T478K (`C/A`)** ủng hộ nhóm `(Delta, Omicron)` gần nhau, trong khi **N501Y (`A/T`)** lại ủng hộ nhóm `(Alpha, Omicron)` gần nhau. Vì vậy **không tồn tại cây nào đồng thời giải thích cả hai cột không có bước thừa** (cây tốt nhất có $P = 9 > 8 = \text{chặn dưới}$).
   - **Bẫy phóng đại trọng số Gap trong `GAP_AS_5TH`:** Khi coi mỗi ký tự `-` là một trạng thái độc lập, một sự kiện sinh học duy nhất là **mất đoạn Δ69–70 dài 6 nucleotide** bị đếm thành **6 biến cố độc lập**, kéo mạnh `Alpha` và `Omicron` thành chị em (`20` điểm vs `26` điểm của `T_Wuhan_Alpha`) dù về lịch sử dịch tễ học thực tế, Alpha (B.1.1.7) và Omicron (BA.1) xuất hiện trên hai nhánh độc lập của SARS-CoV-2 và cùng tiến hóa hội tụ mất đoạn Δ69–70! Đây là minh chứng rất sâu sắc cho lý do **cần thận trọng khi mã hóa indel dài thành từng cột rời rạc**.
3. **Small Parsimony vs Large Parsimony & Giới hạn diễn giải:**
   - Fitch giải **chính xác** bài toán *Small Parsimony* trong thời gian đa thức $O(n \cdot m)$ khi topology đã biết; nhưng tìm cây tốt nhất toàn cục (*Large Parsimony*) là bài toán **NP-hard** (với $n=5$ có 15 cây, nhưng $n=20$ đã lên tới $\approx 2{,}2 \times 10^{20}$ cây).
   - Điểm nhỏ nhất trên vài cây ứng viên chưa chắc là tối ưu toàn cục, cách gán trạng thái tổ tiên thường **không duy nhất** (ví dụ vị trí 5 có cả gốc `A` và gốc `C`), và MP bỏ qua sự khác biệt tốc độ tiến hóa giữa các nhánh (*long-branch attraction*) nên kết quả MP chỉ là **giả thuyết ít thay thế nhất theo mô hình 0/1**, không được khẳng định là "lịch sử tiến hóa thật".

---

## 7. Nhật ký đóng góp nhóm Gr3 & Khai báo sử dụng AI

### 7.1. Nhật ký đóng góp của 3 thành viên (Nhóm Gr3)
*(Lưu ý: các thành viên điền bổ sung Họ tên & MSSV cụ thể trước khi xuất PDF nộp)*

| Thành viên | Vai trò chính | Phần code / thực nghiệm phụ trách | Kiểm tra & chịu trách nhiệm |
|---|---|---|---|
| **Thành viên 1** (`[Họ tên · MSSV]`) | Lõi thuật toán & Kiểm thử | Cài đặt `src/fitch_core.py`, viết bộ `tests/test_fitch_core.py` (10 mã lỗi, bất biến, Sankoff 0/1, đối chiếu Biopython) | Chạy tay vị trí 5; xác minh 100% unit test & giải thích toàn bộ thuật toán Fitch 2 bước |
| **Thành viên 2** (`[Họ tên · MSSV]`) | Dữ liệu NCBI & Notebook | Truy xuất 6 chủng Coronavirus từ NCBI (`scripts/build_d4_dataset.py`), xây dựng & chạy `notebooks/Lab11_Gr3_C.ipynb`, xuất `presets.json` & `Lab11_Gr3_TestPack.json` | Đối chiếu tọa độ NCBI `NC_045512.2`; kiểm tra phân tích gap policy & viết diễn giải sinh học |
| **Thành viên 3** (`[Họ tên · MSSV]`) | Web tĩnh, Triển khai & Tài liệu | Thiết kế `web/` (SVG từng bước, Tie Explorer, So sánh 2 cây, Quiz Mode, Pyodide), cấu hình GitHub Actions, viết báo cáo & quay video demo | Kiểm thử giao diện trên trình duyệt (5/5 TestPack PASS), kiểm tra link GitHub Pages & tài liệu nộp |

### 7.2. Khai báo sử dụng AI (Bắt buộc)
- **Công cụ sử dụng:** Trợ lý AI lập trình Antigravity (hỗ trợ viết mã, gợi ý cấu trúc giao diện web SVG + Pyodide, truy xuất API NCBI và rà soát tài liệu).
- **Phần được AI hỗ trợ:** Gợi ý cấu trúc module chuẩn hóa `src/fitch_core.py`, khung HTML/CSS/JS cho ứng dụng web tĩnh tương tác, kịch bản sinh Notebook và định dạng tài liệu Markdown/HTML.
- **Cách nhóm kiểm tra và chịu trách nhiệm:**
  1. Tự chạy tay vị trí 5 (`D1`, `T1`) và trường hợp hòa gốc `A/C` để đối chiếu từng tập `S_v` và điểm số trước khi chạy code.
  2. Đối chiếu kết quả tự động bằng 2 hệ thống độc lập là thuật toán `Sankoff (0/1)` và thư viện `Biopython ParsimonyScorer` (khớp 20/20 cặp và 15/15 topology).
  3. Chạy bộ kiểm thử tự động `pytest` (9 nhóm test bao phủ 10 mã lỗi và bất biến) và kiểm thử tương tác trực tiếp tất cả 5 ca trong `Lab11_Gr3_TestPack.json` trên trình duyệt thực tế. Mọi thành viên trong nhóm đều nắm vững logic thuật toán và sẵn sàng giải thích mọi đoạn code/kết quả khi vấn đáp.
