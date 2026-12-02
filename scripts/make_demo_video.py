"""Generate a complete <=3min Vietnamese AI-narrated demo video (Lab11_Gr3_Demo.mp4).

Uses:
- Local static server (scripts/serve_local.py) + Playwright (recording real UI interactions)
- Microsoft Edge TTS (vi-VN-HoaiMyNeural) for natural Vietnamese AI voiceover
- Pillow for crisp 1280x720 intro/outro title cards
- FFmpeg to align per-scene video durations with audio narration and export MP4 + SRT
"""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import threading

from gtts import gTTS
from PIL import Image, ImageDraw, ImageFont
from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import serve_local  # noqa: E402

OUT_MP4 = ROOT / "deliverables" / "Lab11_Gr3_Demo.mp4"
OUT_SRT = ROOT / "deliverables" / "Lab11_Gr3_Demo.srt"
WIDTH, HEIGHT = 1280, 720

SCENES = [
    {
        "id": "01_intro",
        "text": (
            "Xin chào thầy cô và các bạn. Đây là sản phẩm bài tập lớn Lab 11 Hướng C của Nhóm G R 3, "
            "gồm ba thành viên: Đinh Thị Hồng Minh, Hoàng Thị Hải Hằng và Trần Quang Tuấn. "
            "Nhóm xây dựng ứng dụng web tương tác Fitch Parsimony Studio minh họa thuật toán Fitch từng bước, "
            "chạy trực tiếp bằng Python trên trình duyệt."
        ),
        "kind": "card",
    },
    {
        "id": "02_step_d1",
        "text": (
            "Khi mở ứng dụng trên GitHub Pages, dữ liệu chuẩn D1 gồm năm mẫu virus hiển thị ngay lập tức, "
            "đồng thời lõi Python Fitch Core được nạp qua Pyodide. "
            "Tại vị trí số 5 trên cây T1, khi bấm Tiếp từng bước ở pha Hậu thứ tự: nút X lấy hợp cho cộng một điểm, "
            "nút W lấy giao giữ nguyên điểm, nút Y lấy hợp cộng một, và nút gốc R giao còn tập A, C, đạt tổng điểm bằng 2. "
            "Sang pha Tiền thứ tự, thuật toán gán trạng thái tổ tiên và tô màu cam hai cạnh có đột biến thay đổi trạng thái."
        ),
        "kind": "browser",
    },
    {
        "id": "03_tie_break",
        "text": (
            "Đặc biệt, ở khung Trường hợp hòa, người học có thể chuyển từ phương án mặc định gốc R bằng A "
            "sang phương án hòa gốc R bằng C và bật chế độ So sánh song song. "
            "Hai sơ đồ cạnh nhau chứng minh rõ ràng: vị trí cạnh đột biến có thể thay đổi, "
            "nhưng tổng số thay đổi tối ưu vẫn luôn giữ nguyên bằng 2."
        ),
        "kind": "browser",
    },
    {
        "id": "04_d4_compare",
        "text": (
            "Tiếp theo là bộ dữ liệu thật D4 gồm sáu chủng Coronavirus vùng Spike truy xuất từ N C B I. "
            "Khi chọn chính sách bỏ cột chứa gap, cây Alpha Omicron và Wuhan Alpha hòa nhau ở mức 9 điểm. "
            "Nhưng khi chuyển sang coi gap là trạng thái thứ năm, mất đoạn 6 nucleotide làm điểm tăng vọt lên 20 và 26. "
            "Ở tab So sánh hai cây, biểu đồ cột giúp đối chiếu từng vị trí và xem hai cấu trúc cây cạnh nhau."
        ),
        "kind": "browser",
    },
    {
        "id": "05_quiz_mode",
        "text": (
            "Phần mở rộng của ứng dụng là chế độ Tự kiểm tra Quiz Mode. "
            "Người học tự tích chọn tập Fitch S_v và phép toán Giao hay Hợp cho từng nút trong. "
            "Lõi Python sẽ chấm điểm tức thì và đưa ra giải thích chi tiết bằng tiếng Việt."
        ),
        "kind": "browser",
    },
    {
        "id": "06_error_verify",
        "text": (
            "Ứng dụng tuân thủ chặt chẽ quy tắc không tự sửa dữ liệu lỗi: khi nạp cây ba con U1, "
            "hệ thống báo đúng mã lỗi NOT_BINARY. "
            "Cuối cùng tại tab Kiểm chứng, toàn bộ hai mươi cặp đối chiếu với Biopython và Sankoff đều khớp một trăm phần trăm, "
            "và cả năm ca kiểm thử chéo TestPack đều chạy đạt PASS ngay trên trình duyệt."
        ),
        "kind": "browser",
    },
    {
        "id": "07_outro",
        "text": (
            "Toàn bộ mã nguồn, Jupyter Notebook, báo cáo và link chạy thử trực tuyến đã được đóng gói trên GitHub của nhóm G R 3. "
            "Cảm ơn thầy cô và các bạn đã theo dõi!"
        ),
        "kind": "card",
    },
]


def _font(size: int, bold: bool = False) -> ImageFont.FreeTypeFont | ImageFont.ImageFont:
    candidates = [
        r"C:\Windows\Fonts\segoeuib.ttf" if bold else r"C:\Windows\Fonts\segoeui.ttf",
        r"C:\Windows\Fonts\arialbd.ttf" if bold else r"C:\Windows\Fonts\arial.ttf",
    ]
    for path in candidates:
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def make_title_card(out_png: Path, is_outro: bool = False) -> None:
    img = Image.new("RGB", (WIDTH, HEIGHT), "#f8fafc")
    draw = ImageDraw.Draw(img)
    draw.rectangle([0, 0, WIDTH, 14], fill="#0f766e")
    draw.rectangle([0, HEIGHT - 14, WIDTH, HEIGHT], fill="#0f766e")
    draw.rounded_rectangle([84, 88, WIDTH - 84, HEIGHT - 88], radius=24, fill="#ffffff", outline="#cbd5e1", width=2)

    f_tag = _font(24, bold=True)
    f_h1 = _font(52, bold=True)
    f_sub = _font(28, bold=False)
    f_body = _font(24, bold=False)
    f_mono = _font(22, bold=True)

    if not is_outro:
        draw.text((140, 140), "MAT3390 · NHẬP MÔN TIN SINH HỌC · LAB11 HƯỚNG C", fill="#0f766e", font=f_tag)
        draw.text((140, 200), "Fitch Parsimony Studio", fill="#0f172a", font=f_h1)
        draw.text((140, 276), "Ứng dụng tương tác minh họa thuật toán Fitch (Python + Pyodide)", fill="#475569", font=f_sub)
        draw.line([140, 345, WIDTH - 140, 345], fill="#e2e8f0", width=2)
        draw.text((140, 375), "Nhóm thực hiện: Gr3", fill="#0f766e", font=f_tag)
        draw.text((140, 422), "• Đinh Thị Hồng Minh  —  24001686", fill="#0f172a", font=f_body)
        draw.text((140, 464), "• Hoàng Thị Hải Hằng  —  24001667", fill="#0f172a", font=f_body)
        draw.text((140, 506), "• Trần Quang Tuấn     —  24001719", fill="#0f172a", font=f_body)
        draw.text((140, 566), "github.com/TuanThichCode100/MaxParsimony_Fitch_C", fill="#475569", font=f_mono)
    else:
        draw.text((140, 155), "HOÀN THÀNH DEMO · NHÓM GR3", fill="#0f766e", font=f_tag)
        draw.text((140, 215), "Cảm ơn thầy cô và các bạn!", fill="#0f172a", font=f_h1)
        draw.text((140, 310), "Trải nghiệm trực tuyến tại GitHub Pages:", fill="#475569", font=f_sub)
        draw.rounded_rectangle([140, 365, WIDTH - 140, 435], radius=12, fill="#f0fdfa", outline="#99f6e4", width=2)
        draw.text((168, 385), "https://tuanthichcode100.github.io/MaxParsimony_Fitch_C/", fill="#0f766e", font=f_mono)
        draw.text((140, 470), "Kho mã nguồn & Notebook & Báo cáo:", fill="#475569", font=f_sub)
        draw.text((140, 515), "https://github.com/TuanThichCode100/MaxParsimony_Fitch_C", fill="#0f172a", font=f_mono)

    img.save(out_png)


def synth_all_audio(work_dir: Path) -> list[float]:
    durations: list[float] = []
    for scene in SCENES:
        raw_mp3 = work_dir / f"{scene['id']}_raw.mp3"
        mp3_path = work_dir / f"{scene['id']}.mp3"
        gTTS(scene["text"], lang="vi", slow=False).save(str(raw_mp3))
        subprocess.run(
            [
                "ffmpeg", "-y", "-i", str(raw_mp3),
                "-filter:a", "atempo=1.45",
                "-c:a", "libmp3lame", "-q:a", "2",
                str(mp3_path),
            ],
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        probe = subprocess.check_output(
            [
                "ffprobe",
                "-v",
                "error",
                "-show_entries",
                "format=duration",
                "-of",
                "default=noprint_wrappers=1:nokey=1",
                str(mp3_path),
            ],
            text=True,
        ).strip()
        durations.append(float(probe))
    return durations


def start_local_server(port: int = 8767):
    server = serve_local.ThreadingHTTPServer(("127.0.0.1", port), serve_local.Lab11Handler)
    th = threading.Thread(target=server.serve_forever, daemon=True)
    th.start()
    return server


def _launch_browser(p):
    for channel in ("msedge", "chrome", None):
        try:
            kwargs = {"headless": True}
            if channel:
                kwargs["channel"] = channel
            return p.chromium.launch(**kwargs)
        except Exception:
            continue
    raise RuntimeError("No Chromium/Edge/Chrome browser available for Playwright.")


def record_browser_scenes(work_dir: Path, url: str) -> dict[str, Path]:
    recorded: dict[str, Path] = {}
    with sync_playwright() as p:
        browser = _launch_browser(p)

        def new_rec_page():
            ctx = browser.new_context(
                viewport={"width": WIDTH, "height": HEIGHT},
                record_video_dir=str(work_dir / "raw_vid"),
                record_video_size={"width": WIDTH, "height": HEIGHT},
            )
            page = ctx.new_page()
            page.goto(url, wait_until="domcontentloaded")
            page.locator("#engine-status-text").filter(has_not_text="Đang khởi tạo").wait_for(
                state="visible", timeout=35000
            )
            return ctx, page

        # Scene 02: D1 Step-by-step
        ctx, page = new_rec_page()
        page.wait_for_timeout(1200)
        page.locator("#btn-toggle-inputs").click()
        page.wait_for_timeout(800)
        for _ in range(12):
            if page.locator("#btn-next").is_disabled():
                break
            page.locator("#btn-next").click()
            page.wait_for_timeout(950)
        page.wait_for_timeout(1500)
        vpath = page.video.path()
        ctx.close()
        recorded["02_step_d1"] = Path(vpath)

        # Scene 03: Tie break & parallel compare
        ctx, page = new_rec_page()
        page.locator("#btn-toggle-inputs").click()
        page.locator("#btn-last").click()
        page.wait_for_timeout(900)
        page.locator('#tie-buttons [data-tie-idx="1"]').click()
        page.wait_for_timeout(1400)
        page.locator("#btn-toggle-tie-compare").click()
        page.locator("#tie-parallel-panel").scroll_into_view_if_needed()
        page.wait_for_timeout(3200)
        vpath = page.video.path()
        ctx.close()
        recorded["03_tie_break"] = Path(vpath)

        # Scene 04: D4 DROP_GAPS -> GAP_AS_5TH -> Tab 2
        ctx, page = new_rec_page()
        page.locator("#preset-select").select_option("D4_Corona_DROP")
        page.wait_for_timeout(2000)
        page.locator("#preset-select").select_option("D4_Corona_5TH")
        page.wait_for_timeout(2200)
        page.locator('.tab[data-tab="compare"]').click()
        page.wait_for_timeout(2200)
        page.locator("#svg-compare-1").scroll_into_view_if_needed()
        page.wait_for_timeout(2800)
        vpath = page.video.path()
        ctx.close()
        recorded["04_d4_compare"] = Path(vpath)

        # Scene 05: Quiz Mode
        ctx, page = new_rec_page()
        page.locator("#btn-toggle-inputs").click()
        page.locator('.tab[data-tab="quiz"]').click()
        page.wait_for_timeout(1200)
        page.locator('input[name="quiz-set"][value="A"]').check()
        page.wait_for_timeout(500)
        page.locator('input[name="quiz-set"][value="C"]').check()
        page.wait_for_timeout(500)
        page.locator('input[name="quiz-op"][value="UNION"]').check()
        page.wait_for_timeout(600)
        page.locator("#btn-quiz-check").click()
        page.locator("#quiz-feedback").wait_for(state="visible", timeout=5000)
        page.wait_for_timeout(2800)
        vpath = page.video.path()
        ctx.close()
        recorded["05_quiz_mode"] = Path(vpath)

        # Scene 06: Error NOT_BINARY + Tab 4 5/5 PASS
        ctx, page = new_rec_page()
        page.locator("#btn-test-error").click()
        page.locator("#error-banner").wait_for(state="visible", timeout=5000)
        page.wait_for_timeout(2400)
        page.locator("#btn-reset-preset").click()
        page.wait_for_timeout(900)
        page.locator('.tab[data-tab="verify"]').click()
        page.wait_for_timeout(1200)
        page.locator("#btn-run-testpack").scroll_into_view_if_needed()
        page.locator("#testpack-summary").filter(has_text="5/5 PASS").wait_for(state="visible", timeout=15000)
        page.wait_for_timeout(3000)
        vpath = page.video.path()
        ctx.close()
        recorded["06_error_verify"] = Path(vpath)

        browser.close()
    return recorded


def _fmt_srt_time(sec: float) -> str:
    ms = int(round(sec * 1000))
    hh, rem = divmod(ms, 3600000)
    mm, rem = divmod(rem, 60000)
    ss, ms = divmod(rem, 1000)
    return f"{hh:02d}:{mm:02d}:{ss:02d},{ms:03d}"


def build_final_video(work_dir: Path, durations: list[float], raw_videos: dict[str, Path]) -> None:
    segment_files: list[Path] = []
    srt_lines: list[str] = []
    t_cursor = 0.0

    for idx, (scene, aud_dur) in enumerate(zip(SCENES, durations), start=1):
        sid = scene["id"]
        seg_dur = aud_dur + 0.8
        mp3_path = work_dir / f"{sid}.mp3"
        seg_mp4 = work_dir / f"{sid}_seg.mp4"

        if scene["kind"] == "card":
            png_path = work_dir / f"{sid}.png"
            make_title_card(png_path, is_outro=(sid == "07_outro"))
            cmd = [
                "ffmpeg", "-y",
                "-loop", "1", "-t", f"{seg_dur:.2f}", "-i", str(png_path),
                "-i", str(mp3_path),
                "-vf", f"scale={WIDTH}:{HEIGHT},fps=30,format=yuv420p",
                "-c:v", "libx264", "-preset", "fast", "-crf", "20",
                "-c:a", "aac", "-b:a", "192k", "-ar", "44100",
                "-af", f"apad=pad_dur=0.8",
                "-t", f"{seg_dur:.2f}",
                str(seg_mp4),
            ]
        else:
            raw_vid = raw_videos[sid]
            vid_dur = float(
                subprocess.check_output(
                    [
                        "ffprobe", "-v", "error",
                        "-show_entries", "format=duration",
                        "-of", "default=noprint_wrappers=1:nokey=1",
                        str(raw_vid),
                    ],
                    text=True,
                ).strip()
            )
            pad_needed = max(0.0, seg_dur - vid_dur)
            vf = (
                f"scale={WIDTH}:{HEIGHT}:force_original_aspect_ratio=decrease,"
                f"pad={WIDTH}:{HEIGHT}:(ow-iw)/2:(oh-ih)/2:color=#f8fafc,"
                f"tpad=stop_mode=clone:stop_duration={pad_needed:.2f},"
                f"fps=30,format=yuv420p"
            )
            cmd = [
                "ffmpeg", "-y",
                "-i", str(raw_vid),
                "-i", str(mp3_path),
                "-vf", vf,
                "-c:v", "libx264", "-preset", "fast", "-crf", "20",
                "-c:a", "aac", "-b:a", "192k", "-ar", "44100",
                "-af", "apad=pad_dur=0.8",
                "-t", f"{seg_dur:.2f}",
                str(seg_mp4),
            ]

        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        segment_files.append(seg_mp4)
        srt_lines.append(f"{idx}\n{_fmt_srt_time(t_cursor)} --> {_fmt_srt_time(t_cursor + aud_dur)}\n{scene['text']}\n")
        t_cursor += seg_dur

    concat_list = work_dir / "concat.txt"
    concat_list.write_text("\n".join(f"file '{p.as_posix()}'" for p in segment_files), encoding="utf-8")

    OUT_MP4.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            "ffmpeg", "-y",
            "-f", "concat", "-safe", "0", "-i", str(concat_list),
            "-c", "copy",
            str(OUT_MP4),
        ],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    OUT_SRT.write_text("\n".join(srt_lines), encoding="utf-8")
    print(f"Done! Video: {OUT_MP4} ({t_cursor:.1f}s) | Subtitles: {OUT_SRT}")


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="fitch_demo_") as tmp:
        work_dir = Path(tmp)
        (work_dir / "raw_vid").mkdir()
        print("1/3 Synthesizing Vietnamese AI voiceover (gTTS)...")
        durations = synth_all_audio(work_dir)
        print("2/3 Recording live browser interactions...")
        server = start_local_server(8767)
        try:
            raw_videos = record_browser_scenes(work_dir, "http://127.0.0.1:8767/")
        finally:
            server.shutdown()
            server.server_close()
        print("3/3 Assembling final MP4 and SRT...")
        build_final_video(work_dir, durations, raw_videos)


if __name__ == "__main__":
    main()
