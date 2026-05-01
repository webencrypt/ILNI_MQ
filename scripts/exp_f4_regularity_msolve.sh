#!/usr/bin/env bash
# ============================================================================
# ILNI-MQ Section 4 -- Empirical degree-of-regularity validation (msolve)
# ----------------------------------------------------------------------------
# Generates toy ILNI-MQ public systems in msolve's `.ms` input format and
# pipes them through the F4 implementation of msolve, recording (a) the
# Groebner-basis degree achieved and (b) the wall-clock runtime.
#
# Why msolve?
#   - msolve [Berthomieu-Eder-Safey-El-Din 2021] is the state-of-the-art
#     open-source F4 implementation in C and is what serious cryptanalysts
#     use to falsify MQ heuristics.
#   - Cross-checking the SageMath result with msolve closes the loophole that
#     Sage's PolynomialSequence wrapper might silently fall back on a
#     less-aggressive engine (e.g. slimgb) for small inputs.
#
# Setup
# -----
#   git clone https://github.com/algebraic-solving/msolve.git
#   cd msolve && ./autogen.sh && ./configure && make
#   export MSOLVE_BIN="$(pwd)/binary/msolve"
#
#   cd /path/to/ILNI_MQ_C
#   bash scripts/exp_f4_regularity_msolve.sh
#
# Output
# ------
#   A markdown-style table to stdout, mirroring Table 2 of the paper.
# ============================================================================

set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORK_DIR="$(mktemp -d -t ilni_msolve_XXXXXX)"
trap "rm -rf '$WORK_DIR'" EXIT

MSOLVE_BIN="${MSOLVE_BIN:-msolve}"
if ! command -v "$MSOLVE_BIN" >/dev/null 2>&1; then
    echo "ERROR: msolve binary not found. Set \$MSOLVE_BIN or add msolve to PATH." >&2
    exit 1
fi

PARAM_SETS=(
    "12,6,2"
    "16,8,2"
    "20,10,2"
    "24,12,2"
)

Q=16

# ----------------------------------------------------------------------------
# Generate one toy ILNI-MQ system in msolve format
# ----------------------------------------------------------------------------
generate_one_system() {
    local n="$1" m="$2" k="$3" outfile="$4" seed="$5"
    python3 - <<PYEOF > "$outfile"
import random, sys
random.seed($seed)

n = $n
m = $m
k = $k
q = $Q
nlin = 2 * k
total_vars = n + nlin

vars_x = [f"x{i}" for i in range(n)]
vars_z = [f"z{i}" for i in range(nlin)]
all_vars = vars_x + vars_z

def rand():
    return random.randrange(q)

def fmt_term(coeff, mono):
    if coeff == 0:
        return None
    if mono == "":
        return str(coeff)
    if coeff == 1:
        return mono
    return f"{coeff}*{mono}"

def emit_poly(terms):
    parts = [t for t in terms if t is not None]
    if not parts:
        return "0"
    return "+".join(parts).replace("+-", "-")

# UOV central map: oil-oil block strictly zero
v = n - m
vinegar = vars_x[:v]
oil = vars_x[v:]
public = []

central = []
for _ in range(m):
    terms = []
    for i in range(v):
        for j in range(i, v):
            terms.append(fmt_term(rand(), f"{vinegar[i]}*{vinegar[j]}"))
    for i in range(v):
        for j in range(m):
            terms.append(fmt_term(rand(), f"{vinegar[i]}*{oil[j]}"))
    for vname in vars_x:
        terms.append(fmt_term(rand(), vname))
    terms.append(fmt_term(rand(), ""))
    central.append(terms)

# Dense Gmask: all oil-oil non-zero
for _ in range(k):
    terms = []
    for i in range(n):
        for j in range(i, n):
            terms.append(fmt_term(rand(), f"{vars_x[i]}*{vars_x[j]}"))
    for vname in vars_x:
        terms.append(fmt_term(rand(), vname))
    terms.append(fmt_term(rand(), ""))
    central.append(terms)

# Random affine S over Z_q -> public m+k equations + linear-in-z mixing
for _ in range(m + k):
    coeffs = [rand() for _ in range(m + k)]
    merged = []
    for c, terms in zip(coeffs, central):
        if c == 0:
            continue
        for t in terms:
            if t is None:
                continue
            merged.append(f"{c}*({t})")
    for ell in range(nlin):
        c = rand()
        if c != 0:
            merged.append(f"{c}*{vars_z[ell]}")
    public.append(merged)

# msolve format:
#   <var-list>
#   <field-modulus>
#   <poly1>,
#   <poly2>,
#   ...
#   <polyN>
print(",".join(all_vars))
print(q)
poly_strings = [emit_poly(p) for p in public]
print(",\n".join(poly_strings))
PYEOF
}

# ----------------------------------------------------------------------------
# Run msolve on one input file and report (d_reg, runtime)
# ----------------------------------------------------------------------------
run_msolve() {
    local infile="$1"
    local outfile="${infile%.ms}.gb"
    local logfile="${infile%.ms}.log"
    local t_start t_end runtime status

    t_start=$(date +%s.%N)
    if "$MSOLVE_BIN" -v 2 -g 2 -f "$infile" -o "$outfile" >"$logfile" 2>&1; then
        status="ok"
    else
        status="failed"
    fi
    t_end=$(date +%s.%N)
    runtime=$(echo "$t_end $t_start" | awk '{printf "%.2f", $1-$2}')

    # Parse the maximum degree printed by msolve's verbose mode.
    local max_deg
    max_deg=$(grep -E "(degree|d_reg)" "$logfile" | awk '{for(i=1;i<=NF;i++) if($i+0==$i) print $i}' | sort -n | tail -1)
    [[ -z "$max_deg" ]] && max_deg="?"

    echo "$status $max_deg ${runtime}s"
}

# ----------------------------------------------------------------------------
# Main sweep
# ----------------------------------------------------------------------------
echo "## ILNI-MQ degree-of-regularity validation (msolve)"
echo
printf "| %-10s | %-6s | %-7s | %-12s | %-10s | %-10s |\n" \
       "(n,m,k)" "eqs"   "vars"    "msolve_dreg" "status"   "time"
printf "| %-10s | %-6s | %-7s | %-12s | %-10s | %-10s |\n" \
       "----------" "------" "-------" "------------" "----------" "----------"

for spec in "${PARAM_SETS[@]}"; do
    IFS=',' read -r n m k <<<"$spec"
    infile="$WORK_DIR/system_${n}_${m}_${k}.ms"
    generate_one_system "$n" "$m" "$k" "$infile" "$((0xCAFE + n*100 + m*10 + k))"
    total_n=$((n + 2*k))
    total_m=$((m + k))
    read -r status max_deg runtime <<<"$(run_msolve "$infile")"
    printf "| %-10s | %-6s | %-7s | %-12s | %-10s | %-10s |\n" \
           "($n,$m,$k)" "$total_m" "$total_n" "$max_deg" "$status" "$runtime"
done

echo
echo "Interpretation: empirical d_reg should track the Bardet-Faugere-Salvy"
echo "semi-regular prediction within +/- 1, validating the heuristic on which"
echo "the TII MQ Estimator's bound (>= 2^200) for ILNI-MQ relies."
