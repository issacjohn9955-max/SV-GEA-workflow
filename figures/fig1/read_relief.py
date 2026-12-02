"""Crop the historical 5400 × 2700 Plate Carrée JPEG and save raw RGB."""
import sys
from PIL import Image

source, output, *extent = sys.argv[1:]
west, east, south, north = map(float, extent)
with Image.open(source) as relief:
    if relief.size != (5400, 2700):
        raise ValueError("Unexpected dimensions for the historical relief image")
    box = ((west + 180) * 15, (90 - north) * 15,
           (east + 180) * 15, (90 - south) * 15)
    if any(value != int(value) for value in box):
        raise ValueError("Crop must align with relief pixel edges")
    image = relief.convert("RGB").crop(tuple(map(int, box)))
    image.thumbnail((2300, 1400), Image.Resampling.LANCZOS)
    with open(output, "wb") as stream:
        stream.write(f"{image.width} {image.height}\n".encode("ascii"))
        stream.write(image.tobytes())
