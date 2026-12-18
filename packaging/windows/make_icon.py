"""Draw kinetiq's program icon (kinetiq.ico): a white "k" on a cyan-to-blue rounded square.

Run once after changing the design: python packaging/windows/make_icon.py
"""

from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

HERE = Path(__file__).parent
SIZE = 1024
FONTS = ["/usr/share/fonts/opentype/inter/Inter-ExtraBold.otf", "C:/Windows/Fonts/segoeuib.ttf",
         "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"]


def draw() -> Image.Image:
    # diagonal gradient #06b6d4 -> #2563eb
    grad = Image.new("RGB", (SIZE, SIZE))
    px = grad.load()
    a, b = (6, 182, 212), (37, 99, 235)
    for y in range(SIZE):
        for x in range(SIZE):
            t = (x + y) / (2 * SIZE - 2)
            px[x, y] = tuple(round(a[i] + (b[i] - a[i]) * t) for i in range(3))
    mask = Image.new("L", (SIZE, SIZE), 0)
    ImageDraw.Draw(mask).rounded_rectangle([0, 0, SIZE - 1, SIZE - 1], radius=SIZE // 4.5, fill=255)
    icon = Image.new("RGBA", (SIZE, SIZE), (0, 0, 0, 0))
    icon.paste(grad, (0, 0), mask)
    font = next(ImageFont.truetype(f, int(SIZE * 0.78)) for f in FONTS if Path(f).exists())
    d = ImageDraw.Draw(icon)
    box = d.textbbox((0, 0), "k", font=font)
    w, h = box[2] - box[0], box[3] - box[1]
    d.text(((SIZE - w) / 2 - box[0], (SIZE - h) / 2 - box[1] - SIZE * 0.01), "k", font=font, fill="white")
    return icon


if __name__ == "__main__":
    image = draw()
    image.resize((256, 256), Image.LANCZOS).save(HERE / "kinetiq.png")
    image.save(HERE / "kinetiq.ico", sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
    print("wrote", HERE / "kinetiq.ico")
