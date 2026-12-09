import argparse
import glob
import os
import re
import subprocess

# Joins <tag>_part_0.mp4, <tag>_part_1.mp4, ... written by read_xyc_anim.py into <tag>.mp4.
# Parts may have different frame rates; the concat filter keeps each part's own timing.
parser = argparse.ArgumentParser()
parser.add_argument("tags", nargs="*", help="tag strings to combine (default: every tag with parts in --dir)")
parser.add_argument("--dir", default="./animations/")
args = parser.parse_args()

def part_number(path):
    return int(re.search(r"_part_(\d+)\.mp4$", path).group(1))

tags = args.tags
if len(tags) == 0:
    tags = sorted(set(re.sub(r"_part_\d+\.mp4$", "", os.path.basename(p)) for p in glob.glob(os.path.join(args.dir, "*_part_*.mp4"))))

for tag_string in tags:
    parts = sorted(glob.glob(os.path.join(args.dir, glob.escape(tag_string) + "_part_*.mp4")), key=part_number)
    if len(parts) == 0:
        print("No parts found for", tag_string)
        continue
    combined_path = os.path.join(args.dir, tag_string + ".mp4")
    cmd = ["ffmpeg", "-y", "-v", "error"]
    for p in parts:
        cmd += ["-i", p]
    cmd += ["-filter_complex", "concat=n=" + str(len(parts)) + ":v=1:a=0", "-fps_mode", "vfr", "-c:v", "libx264", "-pix_fmt", "yuv420p", combined_path]
    subprocess.run(cmd, check=True)
    print("Combined", len(parts), "parts ->", combined_path)
