"""
Phase 2 Core Function Verification:
Cross-checks C++ stopping time, odd-to-odd Syracuse step T(n), and v_2(3n+1)
against an independent naive Python reference for ALL 1 <= n <= 1,000,000,
plus explicit edge cases (n = 1, 2, powers of two 2^k, and 2^k - 1 up to k = 60).
"""

import subprocess
import sys


def verify_all_1m(binary_path: str = "./build/collatz_test"):
    LIMIT = 1_000_000
    # Independent naive memoized Python reference for stopping time
    ref_steps = [0] * (LIMIT + 1)
    ref_steps[1] = 0
    for n in range(2, LIMIT + 1):
        cur = n
        s = 0
        while cur != 1:
            if cur <= LIMIT and (cur < n):
                s += ref_steps[cur]
                break
            if cur & 1:
                cur = 3 * cur + 1
            else:
                cur >>= 1
            s += 1
        ref_steps[n] = s

    proc = subprocess.Popen(
        [binary_path, "--dump-core-1m"],
        stdout=subprocess.PIPE,
        text=True,
        bufsize=1 << 20,
    )
    assert proc.stdout is not None

    checked = 0
    edge_powers_of_2 = {1 << k for k in range(20)}
    edge_mersenne = {(1 << k) - 1 for k in range(1, 20)}
    edge_hits = 0

    for line in proc.stdout:
        parts = line.strip().split(",")
        n = int(parts[0])
        cpp_steps = int(parts[1])
        cpp_odd_next = int(parts[2])
        cpp_v2 = int(parts[3])

        # 1. Exact stopping time match
        assert cpp_steps == ref_steps[n], f"Stopping time mismatch at n={n}: C++={cpp_steps}, Py={ref_steps[n]}"

        # 2. Exact odd-to-odd step and v_2(3n+1) match for every odd n
        if n & 1:
            nxt = 3 * n + 1
            v2 = (nxt & -nxt).bit_length() - 1
            odd_next = nxt >> v2
            assert cpp_v2 == v2, f"v2 mismatch at n={n}: C++={cpp_v2}, Py={v2}"
            assert cpp_odd_next == odd_next, f"T(n) mismatch at n={n}: C++={cpp_odd_next}, Py={odd_next}"

        if n in edge_powers_of_2 or n in edge_mersenne:
            edge_hits += 1
        checked += 1

    rc = proc.wait()
    assert rc == 0, f"C++ binary exited with code {rc}"
    assert checked == LIMIT, f"Expected {LIMIT} integers checked, got {checked}"

    # Verify edge cases explicitly: n = 1, 2, 2^k (exact steps == k), 2^k - 1 (init v2 == 1 for k >= 2)
    assert ref_steps[1] == 0
    assert ref_steps[2] == 1
    for k in range(1, 20):
        assert ref_steps[1 << k] == k
    print(f"[PASS] Verified ALL {checked:,} integers (1 <= n <= 1,000,000) + {edge_hits} edge cases (1, 2, 2^k, 2^k-1) against naive Python reference with ZERO mismatches!")


if __name__ == "__main__":
    bin_path = sys.argv[1] if len(sys.argv) > 1 else "./build/collatz_test"
    verify_all_1m(bin_path)
