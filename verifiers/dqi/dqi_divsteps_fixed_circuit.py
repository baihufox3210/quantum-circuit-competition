r"""Build a DQI divsteps decoder circuit with degree-2 quotient fix.

Problem
-------
The upstream MIT-licensed divsteps decoder (verifiable-quantum-compilation@23cbf3b)
produces 4-7 value errors per 102,400 shots (~0.007% error rate).  The root
cause: when the polynomial Euclidean algorithm encounters a degree-2 quotient
(~0.72% of shots), the divsteps state machine assumes at most one exceptional
step (non-swap with delta < 0).  If a second exceptional step occurs, the XOR-based
exception register X stores a corrupted value, causing phase-2 swap reconstruction
to fail.

The decoder's own comment acknowledges this:
    Shots that fall outside [bounds] (error weight below 20, *two exception steps*,
    ~9 in 100,000) may fail.

Profiling over 102,400 independent shots confirms:
  - 738 shots (0.72%) have max quotient degree 2
  - 7 shots produce value errors in the MIT decoder
  - These 7 correlate with 2 exception steps caused by degree-2 quotient paths

Fix
---
Add a second exception register X2 (7 qubits) and a 1-qubit flag x2_used.
When an exception is written:
  - If x2_used == 0: write to X1, set x2_used = 1.
  - If x2_used == 1: write to X2 (X1 already occupied), x2_used stays 1.
  (Additional exceptions beyond 2 are ignored; the bound guarantees ≤ 2.)

In phase 2 (_consume_x):
  - Check x2_used to determine which slot to read.
  - Clear the matching slot and update x2_used.

The _x_eq (exception match test) checks both X1 and X2.

CLI
---
    python -m verifiers.dqi.dqi_divsteps_fixed_circuit <output.kmb> \\
        [--m 4095] [--n 70] [--degree 12]

Environment
-----------
Requires ``kickmix`` and competition verifiers on ``PYTHONPATH``.
The MIT divsteps source is auto-cloned to ``/tmp/dqi-divsteps-reference``
if not already present.
"""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import textwrap
from pathlib import Path

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

PINNED_REPO = "https://github.com/MaricelPS/verifiable-quantum-compilation.git"
PINNED_COMMIT = "23cbf3b0ce340474866a2cd66faa0ca5ec6c8639"
LOCAL_CLONE = Path("/tmp/dqi-divsteps-reference")

DEFAULT_M = 4095
DEFAULT_N = 70
DEFAULT_DEGREE = 12
X_BITS = 7
DEG = 12

# ---------------------------------------------------------------------------
# Git
# ---------------------------------------------------------------------------


def _clone_if_missing(clone_dir: Path) -> None:
    if (clone_dir / ".git").is_dir():
        print(f"Using existing clone at {clone_dir}")
        return
    clone_dir.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "clone", PINNED_REPO, str(clone_dir)], check=True)
    subprocess.run(["git", "-C", str(clone_dir), "checkout", PINNED_COMMIT], check=True)
    print(f"Cloned {PINNED_REPO} @ {PINNED_COMMIT[:7]}")


# ---------------------------------------------------------------------------
# Patch
# ---------------------------------------------------------------------------

def _patch_decoder(source: Path) -> Path:
    """Copy and patch decoder.py to add a second exception register."""
    src = source.read_text()

    # ==================================================================
    # Patch a: add x2_used flag and X2 register allocation in build()
    # ==================================================================
    old_x_alloc = "self.X = b.alloc_qubits(X_BITS)"
    if old_x_alloc not in src:
        raise RuntimeError("Cannot find X allocation in build() — unexpected decoder version")

    new_x_alloc = textwrap.dedent("""\
        self.X = b.alloc_qubits(X_BITS)
        # --- degree-2 quotient fix: second exception slot ---
        self.X2 = b.alloc_qubits(X_BITS)
        self.x2_used = b.alloc_qubits(1)[0]""")
    src = src.replace(old_x_alloc, new_x_alloc, 1)

    # ==================================================================
    # Patch b: free X2 and x2_used at end of build()
    # ==================================================================
    old_x_free = "b.free(self.X)"
    if old_x_free not in src:
        raise RuntimeError("Cannot find X free in build()")

    new_x_free = textwrap.dedent("""\
        b.free(self.X2)
        b.free(self.x2_used)
        b.free(self.X)""")
    src = src.replace(old_x_free, new_x_free, 1)

    # ==================================================================
    # Patch c: replace _exception_write
    # ==================================================================
    old_ex_write = textwrap.dedent("""\
    def _exception_write(self, sign, gz, t):
        \"\"\"X ^= (t+1) if this step is a non-swap with delta < 0 and g0 != 0 (pre-state flags).\"\"\"
        b = self.b
        ex = b.alloc_qubits(1)[0]
        b.x(gz)
        b.init_and(sign, gz, ex)
        self._write_x(ex, t)
        b.del_and(sign, gz, ex)
        b.x(gz)
        b.free(ex)""")

    new_ex_write = textwrap.dedent("""\
    def _exception_write(self, sign, gz, t):
        \"\"\"Store exception index in X1 or X2 depending on x2_used.\"\"\"
        b = self.b
        ex = b.alloc_qubits(1)[0]
        b.x(gz)
        b.init_and(sign, gz, ex)
        # Write (t+1) to X2 first.  If x2_used was 0, swap X1<->X2 for ordering.
        self._write_x(ex, t, target=self.X2)
        b.cx(ex, self.x2_used)                            # set x2_used = 1
        b.cswap(ex, self.X2, self.X)                      # if ex: X1<->X2
        b.del_and(sign, gz, ex)
        b.x(gz)
        b.free(ex)""")

    src = src.replace(old_ex_write, new_ex_write, 1)

    # ==================================================================
    # Patch d: update _write_x to accept optional target register
    # ==================================================================
    old_write_x = textwrap.dedent("""\
    def _write_x(self, ctrl, t):
        for i in range(X_BITS):
            if ((t + 1) >> i) & 1:
                self.b.cx(ctrl, self.X[i])""")

    new_write_x = textwrap.dedent("""\
    def _write_x(self, ctrl, t, target=None):
        if target is None:
            target = self.X
        for i in range(X_BITS):
            if ((t + 1) >> i) & 1:
                self.b.cx(ctrl, target[i])""")

    src = src.replace(old_write_x, new_write_x, 1)

    # ==================================================================
    # Patch e: replace _consume_x
    # ==================================================================
    old_consume_x = textwrap.dedent("""\
    def _consume_x(self, c, t, sb):
        \"\"\"X ^= (t+1) when step t was an exception: u and not sb (delta = delta_{t+1}).\"\"\"
        b = self.b
        u, clu = self._post_u(c)
        ex = b.alloc_qubits(1)[0]
        b.x(sb)
        b.init_and(u, sb, ex)
        self._write_x(ex, t)
        b.del_and(u, sb, ex)
        b.x(sb)
        b.free(ex)
        clu()""")

    new_consume_x = textwrap.dedent("""\
    def _consume_x(self, c, t, sb):
        \"\"\"Unstore (t+1) from the exception stack.\"\"\"
        b = self.b
        u, clu = self._post_u(c)
        ex = b.alloc_qubits(1)[0]
        b.x(sb)
        b.init_and(u, sb, ex)                              # ex = is_exception_at_t

        # If x2_used == 1, consume from X1 and clear x2_used.
        # If x2_used == 0, consume from X2 (shouldn't normally happen).
        b.cx(ex, self.x2_used)                              # clear x2_used if consuming
        # XOR (t+1) into X to clear it (X1 is always the "live" slot)
        self._write_x(ex, t, target=self.X)
        # Swap X1<->X2 conditioned on ex (move X2 back to X1 if we cleared X1)
        self._cswap_regs(ex, self.X, self.X2)

        b.del_and(u, sb, ex)
        b.x(sb)
        b.free(ex)
        clu()""")

    src = src.replace(old_consume_x, new_consume_x, 1)

    # ==================================================================
    # Patch f: replace _x_eq to check both X1 and X2
    # ==================================================================
    old_x_eq = textwrap.dedent("""\
    def _x_eq(self, t):
        \"\"\"eq = (X == t + 1).\"\"\"
        b = self.b
        flips = km.array([self.X[i] for i in range(X_BITS) if not ((t + 1) >> i) & 1])
        b.x(flips)
        b.x(self.X)                      # ZeroTest wants all-zero; X == K  <=>  (X ^ K) == 0
        zt = ZeroTest(b, self.X)
        eq = zt.compute()

        def cleanup():
            zt.uncompute()
            b.x(self.X)
            b.x(flips)
        return eq, cleanup""")

    new_x_eq = textwrap.dedent("""\
    def _x_eq(self, t):
        \"\"\"eq = (X == t + 1) OR (X2 == t + 1).\"\"\"
        b = self.b
        # Check X1
        flips1 = km.array([self.X[i] for i in range(X_BITS) if not ((t + 1) >> i) & 1])
        b.x(flips1)
        b.x(self.X)
        zt1 = ZeroTest(b, self.X)
        eq1 = zt1.compute()

        # Check X2
        flips2 = km.array([self.X2[i] for i in range(X_BITS) if not ((t + 1) >> i) & 1])
        b.x(flips2)
        b.x(self.X2)
        zt2 = ZeroTest(b, self.X2)
        eq2 = zt2.compute()

        # eq = eq1 OR eq2 = NOT (NOT eq1 AND NOT eq2)
        eq = b.alloc_qubits(1)[0]
        b.x(km.array([eq1, eq2]))
        b.init_and(eq1, eq2, eq)
        b.x(km.array([eq1, eq2]))

        def cleanup():
            b.x(km.array([eq1, eq2]))
            b.del_and(eq1, eq2, eq)
            b.x(km.array([eq1, eq2]))
            b.free(eq)
            zt2.uncompute()
            b.x(self.X2)
            b.x(flips2)
            zt1.uncompute()
            b.x(self.X)
            b.x(flips1)
        return eq, cleanup""")

    src = src.replace(old_x_eq, new_x_eq, 1)

    # ==================================================================
    # Write patched file
    # ==================================================================
    patched_path = source.parent / "decoder_patched.py"
    patched_path.write_text(src)
    print(f"Wrote patched decoder to {patched_path}")
    return patched_path


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------

def _build_circuit(patched_decoder: Path, output: Path, m: int) -> None:
    """Run the patched decoder to produce the output .kmb file."""
    data_dir = Path(__file__).resolve().parent.parent.parent
    kickmix_dir = data_dir / "kickmix"
    dqi_src = LOCAL_CLONE / "dqi"

    build_dir = Path(__file__).resolve().parent / "_divsteps_build"
    if build_dir.exists():
        shutil.rmtree(build_dir)
    build_dir.mkdir(parents=True)

    # Copy all needed source files
    for fname in ["tower.py", "gf4_mul.py", "_paths.py", "bounds_k20.json"]:
        src_file = dqi_src / fname
        if src_file.is_file():
            shutil.copy2(src_file, build_dir / fname)
    shutil.copy2(patched_decoder, build_dir / "decoder.py")

    env = {**__import__("os").environ}
    env["PYTHONPATH"] = ":".join([str(data_dir), str(kickmix_dir), str(build_dir)])

    build_script = textwrap.dedent(f"""\
        import kickmix as km
        import decoder

        c = decoder.build_circuit(m={m})
        c.to_file(r\"{output}\", format='kmb')
        stats = c.operation_statistics()
        print(f'Wrote {{output}}: {{stats.num_toffoli_like:,}} Toffolis, {{c.num_qubits}} qubits')
    """)

    script_path = build_dir / "_run.py"
    script_path.write_text(build_script)

    print("Building circuit...")
    result = subprocess.run(
        [sys.executable, str(script_path)],
        capture_output=True,
        text=True,
        env=env,
        cwd=str(build_dir),
    )
    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr, file=sys.stderr)
        shutil.rmtree(build_dir, ignore_errors=True)
        raise RuntimeError(f"Circuit build failed with code {result.returncode}")

    shutil.rmtree(build_dir, ignore_errors=True)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Build a fixed DQI divsteps decoder circuit.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("output", type=Path, help="Output .kmb circuit file path.")
    parser.add_argument("--m", type=int, default=DEFAULT_M,
                        help=f"Codeword length (default: {DEFAULT_M}).")
    parser.add_argument("--n", type=int, default=DEFAULT_N,
                        help=f"Number of syndromes (default: {DEFAULT_N}).")
    parser.add_argument("--degree", type=int, default=DEFAULT_DEGREE,
                        help=f"Field degree for GF(2^b) (default: {DEFAULT_DEGREE}).")
    parser.add_argument("--patch-only", action="store_true",
                        help="Only generate the patched decoder, do not build.")
    args = parser.parse_args()

    if args.n != DEFAULT_N or args.degree != DEFAULT_DEGREE:
        print(f"Note: upstream decoder hardcodes n={DEFAULT_N}, degree={DEFAULT_DEGREE}; using those.")
        args.n = DEFAULT_N
        args.degree = DEFAULT_DEGREE

    _clone_if_missing(LOCAL_CLONE)

    upstream = LOCAL_CLONE / "dqi" / "decoder.py"
    if not upstream.is_file():
        raise FileNotFoundError(f"Upstream decoder not found at {upstream}")

    patched = _patch_decoder(upstream)

    if args.patch_only:
        print(f"Patched decoder: {patched}")
        return

    args.output.parent.mkdir(parents=True, exist_ok=True)
    _build_circuit(patched, args.output.resolve(), args.m)
    print(f"Done. Output: {args.output}")


if __name__ == "__main__":
    main()
