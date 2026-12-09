# /// script
# dependencies = ["pillow"]
# ///
"""Assemble PNG frames into a looping GIF: make_gif.py out.gif width ms frame1.png frame2.png ..."""
import sys
from PIL import Image
out, width, ms = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
frames = []
for path in sys.argv[4:]:
    im = Image.open(path).convert("RGB")
    if width and im.width != width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    frames.append(im)
# One shared palette from a sample of frames keeps colours steady between frames.
sample = Image.new("RGB", (frames[0].width, frames[0].height * 3))
for k, i in enumerate([0, len(frames) // 3, 2 * len(frames) // 3]):
    sample.paste(frames[i], (0, frames[0].height * k))
palette = sample.quantize(colors=160, method=Image.Quantize.MEDIANCUT)
q = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
q[0].save(out, save_all=True, append_images=q[1:], duration=ms, loop=0, optimize=True)
import os
print(out, len(q), "frames", os.path.getsize(out) // 1024, "KiB")
