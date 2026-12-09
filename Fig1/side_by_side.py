import subprocess
import sys

# Combine two shape animations side by side into one video.
# The shorter video holds its last frame until the longer one finishes.
# Usage: python side_by_side.py [left.mp4 right.mp4 out.mp4]
left = "Low_1200.0_shape.mp4"
right = "High_5000.0_shape.mp4"
output = "Low_1200.0_High_5000.0_side_by_side.mp4"
# Parameter text drawn on each panel
left_text = "k_agg = -60.0,  khat = 40 KBT"
right_text = "k_agg = -100.0,  khat = 120 KBT"
if len(sys.argv) == 4:
    left, right, output = sys.argv[1:4]

def drawtext(text):
    text = text.replace(":", "\\:").replace(",", "\\,")
    return ("drawtext=text='" + text + "':fontsize=28:fontcolor=black"
            ":x=(w-text_w)/2:y=h-90")

def duration(filename):
    out = subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration",
                          "-of", "default=nw=1:nk=1", filename], capture_output = True, text = True, check = True)
    return float(out.stdout)

pad_left = max(0.0, duration(right) - duration(left))
pad_right = max(0.0, duration(left) - duration(right))

# Match heights, pad the shorter clip by cloning its last frame, then stack horizontally
filter_graph = ("[0:v]scale=-2:800," + drawtext(left_text) + ",tpad=stop_mode=clone:stop_duration=" + str(pad_left) + "[l];"
                "[1:v]scale=-2:800," + drawtext(right_text) + ",tpad=stop_mode=clone:stop_duration=" + str(pad_right) + "[r];"
                "[l][r]hstack=inputs=2,pad=ceil(iw/2)*2:ceil(ih/2)*2[v]")

subprocess.run(["ffmpeg", "-y", "-i", left, "-i", right, "-filter_complex", filter_graph,
                "-map", "[v]", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-r", "10", output], check = True)
print("Saved: ", output)
