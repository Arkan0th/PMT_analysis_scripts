import argparse
import subprocess
import sys
import time

parser = argparse.ArgumentParser(description="Run repeated tests")
parser.add_argument("--hv-csv", required=True, help="HV CSV filename")
parser.add_argument("-n", type=int, required=True, help="Number of repeats")
args = parser.parse_args()

print(f"\nLooping {args.n}x command:")
print(f"py -m single_test_procedures.test_run --hv-csv {args.hv_csv} --threshold 40 -t 30\n")

for i in range(1, args.n + 1):
    print(f"\n\nRunning test {i}/{args.n}\n", flush=True)

    subprocess.run([
        sys.executable,
        "-m", "single_test_procedures.test_run",
        "--hv-csv", args.hv_csv,
        "--threshold", "40",
        "-t", "30"
    ])

    time.sleep(2)

print("\nAll tests finished.")
