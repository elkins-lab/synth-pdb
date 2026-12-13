"""Build the 1280x640 GitHub social-preview image for synth-pdb.

GitHub shows this image when the repository is linked on social media, chat
apps and search results. It can't be set through the API: upload the output
under the repository's Settings -> General -> Social preview.

Usage (from the repository root; needs Pillow and matplotlib for its fonts):

    python scripts/make_social_preview.py

Writes docs/images/social-preview.png, built from two gallery renders.
"""

from __future__ import annotations

import os
from pathlib import Path

import matplotlib
from PIL import Image, ImageDraw, ImageFont

ROOT = Path(__file__).resolve().parent.parent
GALLERY = ROOT / "docs" / "images" / "gallery"
OUTPUT = ROOT / "docs" / "images" / "social-preview.png"

WIDTH, HEIGHT = 1280, 640
BACKGROUND = (255, 255, 255)
TITLE_COLOR = (17, 24, 39)
TEXT_COLOR = (55, 65, 81)
ACCENT = (79, 70, 229)
CODE_BACKGROUND = (243, 244, 246)

# matplotlib ships DejaVu fonts, so the image renders the same on any machine.
FONT_DIR = Path(matplotlib.get_data_path()) / "fonts" / "ttf"


def _font(name: str, size: int) -> ImageFont.FreeTypeFont:
    return ImageFont.truetype(os.fspath(FONT_DIR / name), size)


def _structure(name: str, crop_top: int = 0) -> Image.Image:
    """Load a gallery render, drop any baked-in title, and trim the white margin."""
    image = Image.open(GALLERY / name).convert("RGBA")
    flat = Image.new("RGBA", image.size, BACKGROUND + (255,))
    flat.alpha_composite(image)
    flat = flat.convert("RGB").crop((0, crop_top, image.width, image.height))
    # Bounding box of everything that isn't (near-)white.
    mask = flat.point(lambda value: 255 if value < 245 else 0).convert("L")
    box = mask.getbbox()
    return flat.crop(box) if box else flat


def _fit(image: Image.Image, max_width: int, max_height: int) -> Image.Image:
    scale = min(max_width / image.width, max_height / image.height)
    return image.resize((round(image.width * scale), round(image.height * scale)), Image.LANCZOS)


def main() -> None:
    canvas = Image.new("RGB", (WIDTH, HEIGHT), BACKGROUND)
    draw = ImageDraw.Draw(canvas)

    # Accent bar on the left edge.
    draw.rectangle((0, 0, 14, HEIGHT), fill=ACCENT)

    left = 80
    draw.text((left, 150), "synth-pdb", font=_font("DejaVuSans-Bold.ttf", 88), fill=TITLE_COLOR)

    tagline = [
        "Reproducible synthetic protein",
        "structures, plus matching NMR,",
        "SAXS and cryo-EM data",
    ]
    tagline_font = _font("DejaVuSans.ttf", 36)
    y = 280
    for line in tagline:
        draw.text((left, y), line, font=tagline_font, fill=TEXT_COLOR)
        y += 48

    install = "pip install synth-pdb"
    code_font = _font("DejaVuSansMono.ttf", 32)
    text_box = draw.textbbox((0, 0), install, font=code_font)
    pad_x, pad_y = 22, 14
    top = y + 40
    draw.rounded_rectangle(
        (left, top, left + text_box[2] + 2 * pad_x, top + text_box[3] + 2 * pad_y),
        radius=10,
        fill=CODE_BACKGROUND,
    )
    draw.text((left + pad_x, top + pad_y), install, font=code_font, fill=TITLE_COLOR)

    # Two structures on the right: a helix and a random coil.
    # Each gets a 240 px column with a 40 px gap, and the right column stays
    # 40 px clear of the edge, which some sites crop.
    helix = _fit(_structure("alpha_helix.png"), 240, 460)
    coil = _fit(_structure("random_coil.png", crop_top=40), 240, 400)
    canvas.paste(helix, (720 + (240 - helix.width) // 2, (HEIGHT - helix.height) // 2))
    canvas.paste(coil, (1000 + (240 - coil.width) // 2, (HEIGHT - coil.height) // 2))

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    canvas.save(OUTPUT, optimize=True)
    print(f"Wrote {OUTPUT.relative_to(ROOT)} ({WIDTH}x{HEIGHT})")


if __name__ == "__main__":
    main()
