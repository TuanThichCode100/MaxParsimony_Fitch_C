# Fitch Parsimony Studio · MAT3390 Lab11 (Hướng C · Nhóm Gr3)

Ứng dụng web tương tác và bộ thực nghiệm Jupyter Notebook minh họa từng bước **Maximum Parsimony (MP)** và **thuật toán Fitch**, kết hợp lõi Python dùng chung (`src/fitch_core.py`) chạy cả trên Notebook lẫn trực tiếp trên trình duyệt qua **Pyodide (WebAssembly)** và triển khai tự động lên **GitHub Pages**.

- **Thành viên nhóm Gr3:**
  - Đinh Thị Hồng Minh (`24001686`)
  - Hoàng Thị Hải Hằng (`24001667`)
  - Trần Quang Tuấn (`24001719`)
- **Link Live Demo (GitHub Pages):** <https://tuanthichcode100.github.io/MaxParsimony_Fitch_C/>
- **Kho mã nguồn:** <https://github.com/TuanThichCode100/MaxParsimony_Fitch_C>
- **Video Demo (2 phút 43 giây):** [`deliverables/Lab11_Gr3_Demo.mp4`](deliverables/Lab11_Gr3_Demo.mp4) (kèm phụ đề [`Lab11_Gr3_Demo.srt`](deliverables/Lab11_Gr3_Demo.srt))

---

## 1. Cấu trúc sản phẩm nộp (§6 Lab11)

| Hạng mục | Tệp trong repo | Mô tả |
|---|---|---|
| **Phiếu đề bài (§3)** | [`deliverables/Lab11_Gr3_DeBai.md`](deliverables/Lab11_Gr3_DeBai.md) / [`Lab11_Gr3_DeBai.html`](deliverables/Lab11_Gr3_DeBai.html) | Đủ 10 mục theo mẫu Lab11 cho nhóm Gr3 (3 thành viên), mở file `.html` nhấn `Ctrl+P → Save as PDF` để xuất PDF. |
| **Lõi thuật toán & Test** | [`src/fitch_core.py`](src/fitch_core.py), [`tests/test_fitch_core.py`](tests/test_fitch_core.py) | Module Python thuần stdlib: Fitch 2 bước, Sankoff 0/1, 10 mã lỗi chuẩn, 3 chính sách gap, 15 cây 5 lá, Quiz grader. |
| **Notebook & Dữ liệu** | [`notebooks/Lab11_Gr3_C.ipynb`](notebooks/Lab11_Gr3_C.ipynb), [`data/`](data/) | Đã chạy sẵn toàn bộ output, đối chiếu Biopython & Sankoff, xuất `presets.json` và `d4_coronavirus_spike.fasta` (NCBI). |
| **Ứng dụng Web Hướng C** | [`web/`](web/) (`index.html`, `styles.css`, `app.js`) | Minh họa từng bước Tiếp/Lùi, Tie-Break song song, So sánh 2 cây, Quiz Mode tự kiểm tra, chạy TestPack qua Pyodide. |
| **Báo cáo nhóm (5–8 trang)** | [`deliverables/Lab11_Gr3_BaoCao.md`](deliverables/Lab11_Gr3_BaoCao.md) / [`Lab11_Gr3_BaoCao.html`](deliverables/Lab11_Gr3_BaoCao.html) | Đủ chạy tay vị trí 5, kết quả D1–D4, bảng kiểm chứng 3 nguồn, diễn giải homoplasy & khai báo AI. |
| **Gói kiểm thử chéo (§4.3)** | [`deliverables/Lab11_Gr3_TestPack.json`](deliverables/Lab11_Gr3_TestPack.json) | 5 ca kiểm thử chuẩn (neo D1, hòa 4 nghiệm tổ tiên, hòa UPGMA D2, dữ liệu thật NCBI D4, cây lỗi `U1 -> NOT_BINARY`). |

---

## 2. Hướng dẫn chạy nhanh (≤ 1 trang)

### Cách 1: Dùng ngay trực tuyến (Khuyên dùng khi demo)
Mở link **<https://tuanthichcode100.github.io/MaxParsimony_Fitch_C/>** trên trình duyệt hiện đại. Ứng dụng hiển thị dữ liệu mẫu `D1–D4` ngay lập tức (`0ms`) và tự nạp trình thông dịch Python (`Pyodide v0.27.5`) ở nền để nhận mọi cây Newick/FASTA mới nhập từ bàn phím.

> **Lưu ý kích hoạt GitHub Pages lần đầu (10 giây):** Sau khi push repo lên GitHub, vào **Settings → Pages → Build and deployment → Source** chọn **GitHub Actions**. Workflow [`.github/workflows/deploy-pages.yml`](.github/workflows/deploy-pages.yml) sẽ tự đóng gói `web/`, `src/fitch_core.py`, `data/presets.json` và `Lab11_Gr3_TestPack.json` lên GitHub Pages.

### Cách 2: Chạy Web App cục bộ trên máy cá nhân
Do trình duyệt chặn `fetch()` khi mở trực tiếp `file://`, chạy máy chủ tĩnh có sẵn trong repo:
```bash
python scripts/serve_local.py --port 8765
```
Sau đó mở trình duyệt tại **`http://127.0.0.1:8765/`**.

### Cách 3: Chạy lại bộ kiểm thử & Jupyter Notebook
```bash
# 1. Chạy kiểm thử tự động (Fitch vs Sankoff vs Biopython, 10 mã lỗi, 15 cây)
uv run --with pytest --with biopython pytest tests/test_fitch_core.py -v

# 2. Mở hoặc chạy lại toàn bộ Notebook (Restart -> Run All)
uv run --with jupyter --with ipykernel --with nbconvert --with biopython --with matplotlib --with pandas python -m jupyter nbconvert --to notebook --execute --inplace notebooks/Lab11_Gr3_C.ipynb

# 3. Xuất lại bản in A4 HTML cho Phiếu đề bài & Báo cáo (Ctrl+P -> Save as PDF)
uv run --with markdown python scripts/render_docs_html.py
```

---

## 3. Thao tác nhanh trên ứng dụng Web
1. **Tab 1 – Minh họa từng bước:** Chọn bộ dữ liệu (`D1`–`D4`) hoặc dán cây Newick/FASTA mới rồi nhấn **Chạy & Cập nhật**. Bấm chọn vị trí trên thanh chỉ mục (ví dụ `#5` trên `D1`), dùng `Tiếp ▶ / ◀ Lùi / Tự chạy` để xem Bước 1 (Giao/Hợp) và Bước 2 (Gán trạng thái + tô cam cạnh đổi). Mở **So sánh song song** ở khung *Trường hợp hòa* để thấy gốc `R=A` và `R=C` đổi cạnh đột biến nhưng giữ nguyên tổng điểm `2`.
2. **Tab 2 – Nhiều vị trí & So sánh 2 cây:** Xem biểu đồ cột điểm từng vị trí giữa Cây 1 và Cây 2 (`T1=19` vs `T3=25` trên `D1`; `T_Alpha_Omicron=20` vs `T_Wuhan_Alpha=26` trên `D4`), bấm vào bất kỳ cột nào để mở vết từng bước của vị trí đó.
3. **Tab 3 – Tự kiểm tra (Quiz Mode):** Tự tích tập $S_v$, chọn Giao/Hợp ở Bước 1 và trạng thái $a(v)$ ở Bước 2; lõi Python chấm điểm và giải thích ngay tại chỗ.
4. **Tab 4 – Kiểm chứng & TestPack:** Xem bảng đối chiếu 20 cặp `Fitch ↔ Sankoff ↔ Biopython` và nhấn **Chạy lại 5 Test Cases** để xác minh `5/5 PASS` trực tiếp bằng Python trên trình duyệt.

---

## 4. Kịch bản quay Video Demo (≤ 3 phút · Tổng ~2 phút 45 giây)

| Mốc thời gian | Màn hình / Thao tác quay | Lời thuyết minh gợi ý |
|---|---|---|
| **0:00 – 0:25** | Mở `notebooks/Lab11_Gr3_C.ipynb` (lướt nhanh phần kiểm chứng Biopython & bảng D4) rồi chuyển sang link GitHub Pages | Giới thiệu Nhóm Gr3 (Hướng C): xây dựng dữ liệu chuẩn D1–D3 và 6 chủng Coronavirus thật từ NCBI (D4) trên Notebook, dùng chung lõi `fitch_core.py` chạy trực tiếp trên Web qua Pyodide. |
| **0:25 – 1:15** | Ở **Tab 1 (D1, vị trí #5)**: bấm `Tiếp ▶` qua nút `X` (Hợp `+1`), `W` (Giao `0`), `Y` (Hợp `+1`), `R` (Giao `{A,C}`) và Bước 2 tô cam 2 cạnh đổi. Bấm chọn `Gốc R = C` và **So sánh song song** | Minh họa trực quan 2 pha Hậu thứ tự / Tiền thứ tự khớp giá trị neo `P_5(T1)=2`, đồng thời chứng minh cách gán hòa `R=A` vs `R=C` đều tối ưu với 2 thay đổi. |
| **1:15 – 1:55** | Đổi bộ dữ liệu sang **`D4_Corona_DROP`** (tổng điểm hòa `9=9`), rồi đổi sang **`D4_Corona_5TH`** và mở **Tab 2** | Trình bày câu hỏi sinh học trên 6 chủng Coronavirus: khi bỏ gap hai cây hòa ở `9`, nhưng coi gap Δ69–70 là trạng thái thứ 5 làm điểm nhảy lên `20` vs `26` — minh họa tác động của Gap Policy và homoplasy. |
| **1:55 – 2:25** | Chuyển sang **Tab 3 (Quiz Mode)**: tích chọn `A, C` + `Hợp` cho nút `X` và bấm **Kiểm tra đáp án** | Trình diễn tính năng mở rộng tự kiểm tra giúp người học tự chạy tay từng nút và nhận giải thích ngay trên giao diện. |
| **2:25 – 2:45** | Bấm nút **Thử cây lỗi U1** (hiện mã `NOT_BINARY`), rồi mở **Tab 4** chỉ kết quả `5/5 PASS` trên TestPack | Khẳng định quy tắc không tự sửa dữ liệu lỗi (`NOT_BINARY`) và đối chiếu khớp 100% với Biopython, Sankoff & TestPack chéo. |
