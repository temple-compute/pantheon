"""Build workflows/**/assets/cover.svg from .github/scripts/covers.json.

Each cover is a dark text panel on the left and an Unsplash photo on the right
(free Unsplash License, no Unsplash+ photos). Text comes from the "text" lines
in covers.json: badge, title lines, tools.

Run from the repo root, then render the PNGs:
  uv run --with cairosvg --with pillow python .github/scripts/make_covers.py [slug...]
  uv run --with cairosvg python .github/scripts/render_assets.py workflows/*/*/assets/cover.svg
The PNG render needs the Inter font installed (falls back to DejaVu Sans).
"""

import base64
import io
import json
import sys
import urllib.request
from pathlib import Path
from xml.sax.saxutils import escape

import cairosvg
from PIL import Image, ImageChops, ImageFont

ROOT = Path(__file__).resolve().parents[2]
COVERS = json.loads((ROOT / ".github/scripts/covers.json").read_text())
NFCORE_LOGO = "https://raw.githubusercontent.com/nf-core/logos/master/nf-core-logos/nf-core-logo-darkbg.svg"

W, H = 1600, 400
PANEL = "#0f1419"
PHOTO_X = 680
TEXT_X = 80
TEXT_MAX = 560  # keep text clear of the photo fade
LOGO_H = 52


def font(weight, size):
    for name in (f"Inter-{weight}.ttf", "DejaVuSans-Bold.ttf" if weight > 400 else "DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            for p in Path.home().glob(f".local/share/fonts/**/{name}"):
                return ImageFont.truetype(str(p), size)
    return ImageFont.load_default(size)


def fit(text, weight, size, max_w):
    while size > 14 and font(weight, size).getlength(text) > max_w:
        size -= 1
    return size


def data_uri(im, fmt):
    buf = io.BytesIO()
    if fmt == "jpeg":
        im.convert("RGB").save(buf, "JPEG", quality=84, optimize=True, progressive=True)
    else:
        im.save(buf, "PNG", optimize=True)
    return f"data:image/{fmt};base64," + base64.b64encode(buf.getvalue()).decode()


def fetch(url):
    req = urllib.request.Request(url, headers={"User-Agent": "pantheon-covers"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.read()


def photo(spec):
    im = Image.open(io.BytesIO(fetch(f"https://images.unsplash.com/{spec['photo']}?w=2400&q=90&fm=jpg")))
    if spec.get("rotate"):
        im = im.rotate(spec["rotate"], expand=True)
    tw, th = W - PHOTO_X, H
    scale = max(tw / im.width, th / im.height) * spec.get("zoom", 1)
    im = im.resize((round(im.width * scale), round(im.height * scale)), Image.LANCZOS)
    fx, fy = spec.get("focus", [0.5, 0.5])
    x = min(max(round(fx * im.width - tw / 2), 0), im.width - tw)
    y = min(max(round(fy * im.height - th / 2), 0), im.height - th)
    return im.crop((x, y, x + tw, y + th))


def logo(slug, kind):
    """Return (data_uri, width, height, plate_colour) for the logo at LOGO_H tall, or None."""
    if kind == "nf-core":
        png = cairosvg.svg2png(bytestring=fetch(NFCORE_LOGO), output_height=LOGO_H * 3)
        im = Image.open(io.BytesIO(png)).convert("RGBA")
        plate = None
    else:
        im = Image.open(ROOT / slug / "assets/logo.png").convert("RGB")
        bg = im.getpixel((2, 2))
        diff = ImageChops.difference(im, Image.new("RGB", im.size, bg)).convert("L").point(lambda v: 255 if v > 24 else 0)
        im = im.crop(diff.getbbox())
        # light logos sit on a plate of their own background; dark ones blend into the panel
        plate = "#%02x%02x%02x" % bg if sum(bg) > 384 else None
    w = round(im.width * LOGO_H / im.height)
    im = im.resize((w * 3, LOGO_H * 3), Image.LANCZOS)
    return data_uri(im, "png"), w, LOGO_H, plate


def cover(slug, spec):
    badge, *rest = spec["text"]
    *title, tools = rest
    tsize = min(fit(t, 700, 58, TEXT_MAX) for t in title)
    usize = fit(tools, 400, 22, TEXT_MAX)
    lg = logo(slug, spec["logo"]) if spec.get("logo") else None

    # stack: badge, title lines, tools, logo; centred vertically
    blocks = [15, 30] + [tsize * 1.08] * len(title) + [20, usize] + ([30, LOGO_H + (16 if lg[3] else 0)] if lg else [])
    y = (H - sum(blocks)) / 2

    out = [f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Inter, DejaVu Sans, sans-serif">',
           f'<defs><linearGradient id="fade" x1="0" x2="1"><stop offset="0" stop-color="{PANEL}"/><stop offset="1" stop-color="{PANEL}" stop-opacity="0"/></linearGradient></defs>',
           f'<rect width="{W}" height="{H}" fill="{PANEL}"/>',
           f'<image x="{PHOTO_X}" y="0" width="{W - PHOTO_X}" height="{H}" xlink:href="{data_uri(photo(spec), "jpeg")}"/>',
           f'<rect x="{PHOTO_X}" width="200" height="{H}" fill="url(#fade)"/>']
    y += 15
    out.append(f'<text x="{TEXT_X}" y="{y:.0f}" font-size="15" font-weight="600" letter-spacing="2.4" fill="#ffffff">{escape(badge.upper())}</text>')
    y += 30
    for t in title:
        y += tsize * 1.08
        out.append(f'<text x="{TEXT_X}" y="{y - tsize * .2:.0f}" font-size="{tsize}" font-weight="700" letter-spacing="-1.5" fill="#ffffff">{escape(t)}</text>')
    y += 20 + usize
    out.append(f'<text x="{TEXT_X}" y="{y:.0f}" font-size="{usize}" fill="#c9d1da">{escape(tools)}</text>')
    if lg:
        uri, lw, lh, plate = lg
        y += 30
        if plate:
            out.append(f'<rect x="{TEXT_X}" y="{y:.0f}" width="{lw + 28}" height="{lh + 16}" rx="10" fill="{plate}"/>')
            out.append(f'<image x="{TEXT_X + 14}" y="{y + 8:.0f}" width="{lw}" height="{lh}" xlink:href="{uri}"/>')
        else:
            out.append(f'<image x="{TEXT_X}" y="{y:.0f}" width="{lw}" height="{lh}" xlink:href="{uri}"/>')
    out.append("</svg>\n")
    return "\n".join(out)


for slug in sys.argv[1:] or COVERS:
    path = ROOT / slug / "assets/cover.svg"
    path.write_text(cover(slug, COVERS[slug]))
    print(path.relative_to(ROOT))
