
#!/usr/bin/env python3
from pathlib import Path
import sys, json, yaml
from PIL import Image, ImageDraw, ImageFont, ImageChops

ROOT = Path(__file__).resolve().parent
BLUE = "#003B8E"
DEEP_BLUE = "#001F5B"

def get_font(size, bold=False):
    candidates = [
        # Arial Unicode — plná Unicode podpora (⁻¹ funguje)
        "/System/Library/Fonts/Arial Unicode.ttf",
        # DejaVu fallback
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        # Helvetica fallback
        "/System/Library/Fonts/HelveticaNeue.ttc",
        # Arial fallback
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf" if bold else "/System/Library/Fonts/Supplemental/Arial.ttf",
    ]
    for c in candidates:
        if Path(c).exists():
            return ImageFont.truetype(c, size)
    return ImageFont.load_default()

def crop_white(img):
    img = img.convert("RGBA")
    rgb = img.convert("RGB")
    bg = Image.new("RGB", rgb.size, (255,255,255))
    diff = ImageChops.difference(rgb, bg).convert("L")
    mask = diff.point(lambda p: 255 if p > 10 else 0)
    bbox = mask.getbbox()
    return img.crop(bbox) if bbox else img

def fit_contain(img, w, h):
    img = img.convert("RGBA")
    img.thumbnail((w, h), Image.Resampling.LANCZOS)
    out = Image.new("RGBA", (w, h), "white")
    out.alpha_composite(img, ((w-img.width)//2, (h-img.height)//2))
    return out


def fit_contain_aligned(img, w, h, valign="center", bottom_pad=0):
    img = img.convert("RGBA")
    img.thumbnail((w, h - bottom_pad), Image.Resampling.LANCZOS)
    out = Image.new("RGBA", (w, h), "white")
    x = (w - img.width) // 2
    if valign == "bottom":
        y = h - bottom_pad - img.height
    elif valign == "top":
        y = 0
    else:
        y = (h - img.height) // 2
    out.alpha_composite(img, (x, max(0, y)))
    return out


def centered(draw, text, x, y, font, fill="#111111"):
    bbox = draw.textbbox((0,0), text, font=font)
    draw.text((x-(bbox[2]-bbox[0])//2, y), text, font=font, fill=fill)

def title_box(draw, x0, y0, x1, y1, text, font):
    draw.rounded_rectangle([x0,y0,x1,y1], radius=18, fill=BLUE, outline=DEEP_BLUE, width=4)
    bbox = draw.textbbox((0,0), text, font=font)
    tx = (x0+x1-(bbox[2]-bbox[0]))//2
    ty = y0 + (y1-y0-(bbox[3]-bbox[1]))//2 - 3
    draw.text((tx, ty), text, font=font, fill="white")

def vertical_case_box(draw, x0, y0, x1, y1, text, font, color):
    draw.rounded_rectangle([x0,y0,x1,y1], radius=14, fill=color, outline="#001A4F", width=3)
    # rotate text
    w,h = x1-x0, y1-y0
    tmp = Image.new("RGBA", (h, w), (255,255,255,0))
    td = ImageDraw.Draw(tmp)
    bbox = td.textbbox((0,0), text, font=font)
    td.text(((h-(bbox[2]-bbox[0]))//2, (w-(bbox[3]-bbox[1]))//2-3), text, font=font, fill="white")
    rot = tmp.rotate(90, expand=True)
    return rot

def big_label(draw, text, x, y, font):
    bbox = draw.textbbox((x,y), text, font=font)
    draw.rounded_rectangle([bbox[0]-12,bbox[1]-8,bbox[2]+12,bbox[3]+8],
                           radius=10, fill=DEEP_BLUE, outline="white", width=2)
    draw.text((x,y), text, font=font, fill="white")


def footer_box(draw, x0, y0, x1, y1, text, font):
    draw.rounded_rectangle([x0, y0, x1, y1], radius=12, fill="white", outline="#D6D6D6", width=2)
    bbox = draw.textbbox((0,0), text, font=font)
    tx = x0 + (x1-x0-(bbox[2]-bbox[0]))//2
    ty = y0 + (y1-y0-(bbox[3]-bbox[1]))//2 - 2
    draw.text((tx, ty), text, font=font, fill="#202020")


def build(cfg_path):
    cfg_path = Path(cfg_path)
    if not cfg_path.is_absolute():
        cfg_path = ROOT / cfg_path
    cfg = yaml.safe_load(cfg_path.read_text(encoding="utf-8"))
    fig = cfg["figure"]
    s = cfg["settings"]
    panels = cfg["panels"]
    W,H = fig["canvas_px"]
    canvas = Image.new("RGBA", (W,H), "white")
    draw = ImageDraw.Draw(canvas)

    # whole blue border
    border = s["outer_border"]
    draw.rounded_rectangle([border//2,border//2,W-border//2,H-border//2],
                           radius=22, outline=BLUE, width=border)

    main_font = get_font(s["main_title_size"], True)
    metric_font = get_font(s["metric_title_size"], True)
    case_font = get_font(s["case_label_size"], True)
    panel_font = get_font(s["panel_label_size"], True)
    footer_font = get_font(s.get("footer_size", 42), False)

    title_box(draw, s["title_box_x0"], s["title_box_y0"], W-s["title_box_x0"], s["title_box_y1"], fig["title"], main_font)

    labels = list("ABCDEFGHIJ")
    layout = fig["layout"]

    if layout in ("horizontal_2x5", "horizontal_2xN"):
        n_cols = s.get("n_cols", len(panels) // 2)
        row1_label = s.get("row1_label", "CASE001")
        row2_label = s.get("row2_label", "CASE002")
        row1_color = s.get("row1_color", BLUE)
        row2_color = s.get("row2_color", "#A00000")
        row1_outline = s.get("row1_outline", DEEP_BLUE)
        row2_outline = s.get("row2_outline", "#5A0000")

        # case boxes
        c1 = [s["case_box_x0"], s["row1_y"], s["case_box_x1"], s["row1_y"]+s["panel_h"]]
        c2 = [s["case_box_x0"], s["row2_y"], s["case_box_x1"], s["row2_y"]+s["panel_h"]]
        draw.rounded_rectangle(c1, radius=14, fill=row1_color, outline=row1_outline, width=4)
        draw.rounded_rectangle(c2, radius=14, fill=row2_color, outline=row2_outline, width=4)
        for box, text, color in [(c1, row1_label, row1_color), (c2, row2_label, row2_color)]:
            x0,y0,x1,y1=box
            tmp = Image.new("RGBA", (y1-y0, x1-x0), (0,0,0,0))
            td = ImageDraw.Draw(tmp)
            bb = td.textbbox((0,0), text, font=case_font)
            td.text(((tmp.width-(bb[2]-bb[0]))//2, (tmp.height-(bb[3]-bb[1]))//2-4), text, font=case_font, fill="white")
            rot = tmp.rotate(90, expand=True)
            canvas.alpha_composite(rot, (x0, y0))

        for i,p in enumerate(panels):
            row = 0 if i < n_cols else 1
            col = i if i < n_cols else i - n_cols
            x = s["panel_x0"] + col*(s["panel_w"]+s["gap_x"])
            y = s["row1_y"] if row == 0 else s["row2_y"]
            centered(draw, p["title"], x+s["panel_w"]//2, y-s["metric_title_size"]-s["metric_title_gap"], metric_font, fill=DEEP_BLUE)
            img = Image.open(p["image"])
            if s.get("crop_whitespace", True):
                img = crop_white(img)
            img = fit_contain_aligned(img, s["panel_w"], s["panel_h"], s.get("panel_valign", "center"), s.get("panel_bottom_pad", 0))
            canvas.alpha_composite(img, (x,y))
            draw.rectangle([x,y,x+s["panel_w"]-1,y+s["panel_h"]-1], outline="#B8B8B8", width=2)
            big_label(draw, labels[i], x+18, y+14, panel_font)

    elif layout == "vertical_5x2":
        # header case boxes
        title_box(draw, s["case1_header_x0"], s["case_header_y0"], s["case1_header_x1"], s["case_header_y1"], "CASE001", case_font)
        title_box(draw, s["case2_header_x0"], s["case_header_y0"], s["case2_header_x1"], s["case_header_y1"], "CASE002", case_font)

        for i,p in enumerate(panels):
            row = i//2
            col = i%2
            x = s["panel_x0"] + col*(s["panel_w"]+s["gap_x"])
            y = s["panel_y0"] + row*(s["panel_h"]+s["gap_y"])
            centered(draw, p["title"], x+s["panel_w"]//2, y-s["metric_title_size"]-s["metric_title_gap"], metric_font, fill=DEEP_BLUE)
            img = Image.open(p["image"])
            if s.get("crop_whitespace", True):
                img = crop_white(img)
            img = fit_contain_aligned(img, s["panel_w"], s["panel_h"], s.get("panel_valign", "center"), s.get("panel_bottom_pad", 0))
            canvas.alpha_composite(img, (x,y))
            draw.rectangle([x,y,x+s["panel_w"]-1,y+s["panel_h"]-1], outline="#B8B8B8", width=2)
            big_label(draw, labels[i], x+18, y+14, panel_font)
    else:
        raise ValueError(layout)

    # Render configurable footer from YAML config
    if fig.get("footer"):
        footer_box(
            draw,
            s.get("footer_x0", s.get("outer_border", 18) + 35),
            H - s.get("footer_bottom_margin", 115),
            W - s.get("footer_x0", s.get("outer_border", 18) + 35),
            H - s.get("footer_bottom_margin", 115) + s.get("footer_h", 70),
            fig["footer"],
            footer_font
        )

    if fig.get("outdir"):
        outdir = Path(fig["outdir"])
    else:
        outdir = ROOT / "outputs" / fig["name"]
    outdir.mkdir(parents=True, exist_ok=True)
    rgb = canvas.convert("RGB")
    png = outdir / f"{fig['name']}.png"
    tiff = outdir / f"{fig['name']}_600dpi.tiff"
    pdf = outdir / f"{fig['name']}.pdf"
    manifest = outdir / "layout_manifest.json"
    rgb.save(png, dpi=(600,600))
    rgb.save(tiff, dpi=(600,600), compression="tiff_lzw")
    try:
        rgb.save(pdf, resolution=600)
        pdf_out = str(pdf)
    except Exception:
        pdf_out = None
    manifest.write_text(json.dumps({"figure": fig, "settings": s, "panels": panels, "outputs": {"png": str(png), "tiff": str(tiff), "pdf": pdf_out}}, indent=2), encoding="utf-8")
    print(json.dumps({"png": str(png), "tiff": str(tiff), "pdf": pdf_out, "manifest": str(manifest)}, indent=2))

if __name__ == "__main__":
    build(sys.argv[1])
