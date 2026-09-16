# -*- coding: utf-8 -*-
"""Shared helpers for assembling the main figures from panel images (PIL based).

Outputs go to <workspace>/figures_publication (override with FIG_ASSEMBLY_OUT_DIR).
"""
import os
from PIL import Image, ImageDraw, ImageFont

from paths import WORKSPACE, PUBLICATION_FIGURES_DIR

ROOT = WORKSPACE
OUT_DIR = os.environ.get("FIG_ASSEMBLY_OUT_DIR") or PUBLICATION_FIGURES_DIR
os.makedirs(OUT_DIR, exist_ok=True)

UG7 = WORKSPACE   # Stage-1 results/figures live directly under the workspace
TTE = WORKSPACE   # TTE / RCS outputs live under <workspace>/output


def need(path):
    """Resolve an input path and assert that it lies inside the workspace."""
    p = os.path.abspath(path)
    if not p.startswith(os.path.abspath(ROOT) + os.sep):
        raise SystemExit(f"FAIL: input outside the workspace: {p}")
    if not os.path.isfile(p):
        raise SystemExit(f"FAIL: 缺少输入文件: {p}")
    print(f"  [in ] {os.path.relpath(p, ROOT)}")
    return p


def _font(size):
    for f in ("/System/Library/Fonts/Supplemental/Arial Bold.ttf",
              "/System/Library/Fonts/Helvetica.ttc"):
        if os.path.exists(f):
            try:
                return ImageFont.truetype(f, size)
            except Exception:
                pass
    return ImageFont.load_default()


def vstack(paths, out_stem, row_letters=True, pad=24, bg="white", n_lettered=None):
    """按统一宽度竖向堆叠；可在每行左上角标 A/B/C/D。
    n_lettered 限定只给前 n 块标字母（例如末块是共用图例，不参与编号）。

    字母画在每个带标号面板*上方专属的空白条*里，不再直接叠在面板像素上——
    面板自己的标题/表头位置因图而异，叠画容易撞字（例如 Figure4 的
    "Subgroup" 表头被压成 "Aubgroup"）。留白条保证字母永远落在空白处。"""
    ims = [Image.open(need(p)).convert("RGB") for p in paths]
    W = max(i.width for i in ims)
    ims = [i if i.width == W else i.resize((W, round(i.height * W / i.width)), Image.LANCZOS)
           for i in ims]
    fnt = _font(max(28, W // 55))
    band_h = int(fnt.size * 1.8)
    lettered = [row_letters and (n_lettered is None or k < n_lettered) for k in range(len(ims))]
    H = sum(i.height for i in ims) + sum(band_h for f in lettered if f) + pad * (len(ims) - 1)
    canvas = Image.new("RGB", (W, H), bg)
    d = ImageDraw.Draw(canvas)
    y = 0
    for k, im in enumerate(ims):
        if lettered[k]:
            d.text((int(W * 0.008), y + band_h // 2 - fnt.size // 2),
                   chr(ord("A") + k), fill="black", font=fnt)
            y += band_h
        canvas.paste(im, (0, y))
        y += im.height + pad
    return save(canvas, out_stem)


def save(canvas, out_stem):
    png = os.path.join(OUT_DIR, out_stem + ".png")
    pdf = os.path.join(OUT_DIR, out_stem + ".pdf")
    canvas.save(png, dpi=(600, 600))
    canvas.save(pdf, "PDF", resolution=600.0)
    print(f"  [out] {os.path.relpath(png, ROOT)}  {canvas.width}x{canvas.height}")
    print(f"  [out] {os.path.relpath(pdf, ROOT)}")
    return png


def hstack(paths, pad=24, bg="white", letters=None):
    """按统一高度横向并排，返回 Image（不落盘）。letters 可为每块标注面板字母。

    有 letters 时先在整行上方加一条专属空白条画字母，再拼图——避免字母压在
    某个子图自己的左上角标题/表头上（同一条留白策略见 vstack 的注释）。"""
    ims = [Image.open(need(p)).convert("RGB") for p in paths]
    H = max(i.height for i in ims)
    ims = [i if i.height == H else i.resize((round(i.width * H / i.height), H), Image.LANCZOS)
           for i in ims]
    W = sum(i.width for i in ims) + pad * (len(ims) - 1)
    fnt = _font(max(34, W // 60))
    band_h = int(fnt.size * 1.8) if letters else 0
    row = Image.new("RGB", (W, H + band_h), bg)
    d = ImageDraw.Draw(row)
    x = 0
    for k, im in enumerate(ims):
        row.paste(im, (x, band_h))
        if letters:
            d.text((x + 8, band_h // 2 - fnt.size // 2), letters[k], fill="black", font=fnt)
        x += im.width + pad
    return row


def stack_images(ims, letters, out_stem, pad=40, bg="white"):
    """把已经是 Image 的若干块竖向堆叠并标字母。

    字母同样画在每块专属的上方留白条里（见 vstack 注释），不直接叠在块内容上。"""
    W = max(i.width for i in ims)
    ims = [i if i.width == W else i.resize((W, round(i.height * W / i.width)), Image.LANCZOS)
           for i in ims]
    fnt = _font(max(34, W // 60))
    band_h = int(fnt.size * 1.8)
    H = sum(i.height for i in ims) + sum(band_h for lab in letters if lab) + pad * (len(ims) - 1)
    canvas = Image.new("RGB", (W, H), bg)
    d = ImageDraw.Draw(canvas)
    y = 0
    for lab, im in zip(letters, ims):
        if lab:
            d.text((int(W * 0.006), y + band_h // 2 - fnt.size // 2),
                   lab, fill="black", font=fnt)
            y += band_h
        canvas.paste(im, (0, y))
        y += im.height + pad
    return save(canvas, out_stem)
