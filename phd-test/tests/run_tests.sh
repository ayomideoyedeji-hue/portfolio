#!/bin/sh
# Self-test for gbm_filter. Builds fixtures, runs the program and compares the
# results with the outcome worked out by hand from those fixtures.
#
#   ./tests/run_tests.sh            (or)   make test
set -e

here=$(dirname "$0")
root=$(cd "$here/.." && pwd)
bin="$root/gbm_filter"
tmp="$root/tests/tmp"
data="$tmp/data"

[ -x "$bin" ] || { echo "FAIL: $bin not built -- run 'make' first"; exit 1; }

rm -rf "$tmp"
mkdir -p "$tmp"
"$root/tests/make_fixtures.sh" "$data"

pass=0
fail=0

check() {  # check NAME EXPECTED ACTUAL
    if [ "$2" = "$3" ]; then
        pass=$((pass + 1))
        printf 'ok   %s\n' "$1"
    else
        fail=$((fail + 1))
        printf 'FAIL %s\n' "$1"
        printf '     expected: %s\n' "$2"
        printf '     actual:   %s\n' "$3"
    fi
}

feat="$root/examples/features.txt"

# 1. The nine features of the task sheet select exactly two patients.
#    0001 and 2513 are complete; 1389 has [Not Available] for the therapy
#    outcome; 0125 has no drug record; 9999 has no clinical record at all;
#    4925 is complete but has no RNA-seq sample.
got=$("$bin" -i "$feat" -d "$data" -f list -q | tail -n +2 | cut -f1 | tr '\n' ' ')
check "selects only complete patients with RNA-seq" "TCGA-02-0001 TCGA-28-2513 " "$got"

# 2. Samples collapse to patients: 2513 contributes two samples, one patient.
got=$("$bin" -i "$feat" -d "$data" 2>&1 >/dev/null | grep 'RNA-seq patients' | tr -s ' ')
check "six samples collapse to five patients" "RNA-seq patients : 5" "$got"

# 3. A 1:n drug relation yields every distinct value in one cell.
got=$("$bin" -i "$feat" -d "$data" -q | awk -F'\t' '$1=="drug_name"{print $3}')
check "1:n drug rows are merged" "Temozolomide; Bevacizumab" "$got"

# 4. Repeated values across follow-up rows are not duplicated.
got=$("$bin" -i "$feat" -d "$data" -q | awk -F'\t' '$1=="new_tumor_events"{print $2}')
check "repeated follow-up values deduplicated" "YES" "$got"

# 5. Values are read from all three clinical files.
got=$("$bin" -i "$feat" -d "$data" -q | awk -F'\t' '$1=="tumor_tissue_site"{print $2}')
check "value read from clinical_patient" "Brain" "$got"
got=$("$bin" -i "$feat" -d "$data" -q | awk -F'\t' '$1=="route_of_administrations"{print $2}')
check "value read from clinical_drug" "ORAL" "$got"

# 6. CRLF line endings leave no stray carriage return in the output.
got=$("$bin" -i "$feat" -d "$data" -q | grep -c "$(printf '\r')" || true)
check "CRLF input produces clean output" "0" "$got"

# 7. --bracketed-as-value admits 1389, whose only gap was [Not Available],
#    but not 0125, which really has no drug record.
got=$("$bin" -i "$feat" -d "$data" -f list -q --bracketed-as-value | tail -n +2 | cut -f1 | tr '\n' ' ')
check "--bracketed-as-value admits placeholder-only gaps" \
      "TCGA-02-0001 TCGA-19-1389 TCGA-28-2513 " "$got"

# 8. A feature absent from every clinical file empties the result and warns.
printf '"drug_name"\n"no_such_column"\n' > "$tmp/unknown.txt"
got=$("$bin" -i "$tmp/unknown.txt" -d "$data" -f list -q 2>/dev/null | tail -n +2 | wc -l | tr -d ' ')
check "unknown feature yields no patients" "0" "$got"
got=$("$bin" -i "$tmp/unknown.txt" -d "$data" -f list -q 2>&1 >/dev/null | grep -c 'not a column')
check "unknown feature warns" "1" "$got"

# 9. The feature list tolerates quotes, comments, blank lines and odd case.
printf '# a comment\n\nDRUG_NAME\n' > "$tmp/case.txt"
got=$("$bin" -i "$tmp/case.txt" -d "$data" -f list -q 2>/dev/null | tail -n +2 | wc -l | tr -d ' ')
check "comments, blanks and case handled" "3" "$got"

# 10. The long format emits one line per distinct value.
got=$("$bin" -i "$feat" -d "$data" -f long -q | grep -c '^TCGA-28-2513.*drug_name')
check "long format emits one line per value" "2" "$got"

# 11. Exit codes.
"$bin" -i "$tmp/does-not-exist" -d "$data" -q >/dev/null 2>&1 && rc=0 || rc=$?
check "missing input file exits 1" "1" "$rc"
"$bin" -i "$feat" -f bogus -q >/dev/null 2>&1 && rc=0 || rc=$?
check "bad --format exits 2" "2" "$rc"

# 12. An explicit output file holds the same bytes as standard output.
"$bin" -i "$feat" -d "$data" -q -o "$tmp/out.txt"
"$bin" -i "$feat" -d "$data" -q > "$tmp/stdout.txt"
cmp -s "$tmp/out.txt" "$tmp/stdout.txt" && got=same || got=different
check "--output matches standard output" "same" "$got"

# --- the R write.csv dialect used by the real GBM files -------------------
csv="$data/csv"

# 13. Same patients are selected from the comma-separated, row-name-offset,
#     fully quoted variant of the same data.
got=$("$bin" -i "$feat" -d "$csv" -f list -q 2>/dev/null | tail -n +2 | cut -f1 | tr '\n' ' ')
check "csv dialect selects the same patients" "TCGA-02-0001 TCGA-28-2513 " "$got"

# 14. The leading row-name column is detected and compensated for.
got=$("$bin" -i "$feat" -d "$csv" 2>&1 >/dev/null | grep -c 'column shift 1')
check "row-name column shift detected in all three files" "3" "$got"

# 15. A comma inside a quoted field does not split the field or shift columns.
got=$("$bin" -i "$feat" -d "$csv" -q 2>/dev/null | awk -F'\t' '$1=="new_tumor_events"{print $2}')
check "comma inside a quoted field is preserved" "Recurrence, locoregional" "$got"

# 16. bcr_patient_barcode is found even as the last column of the header.
got=$("$bin" -i "$feat" -d "$csv" 2>&1 >/dev/null | grep 'clinical_followup' | grep -c '5 in cohort')
check "barcode column found when it is last" "1" "$got"

# 17. Unquoted NA counts as a missing value: asking only for the therapy
#     outcome admits 0001, 0125 and 2513, but not 1389 whose cell is NA.
printf '"primary_therapy_outcome_success"\n' > "$tmp/one.txt"
got=$("$bin" -i "$tmp/one.txt" -d "$csv" -f list -q 2>/dev/null | tail -n +2 | cut -f1 | tr '\n' ' ')
check "unquoted NA is missing" "TCGA-02-0001 TCGA-06-0125 TCGA-28-2513 " "$got"

# 18. The comma-separated expression matrix header is parsed too.
got=$("$bin" -i "$feat" -d "$csv" 2>&1 >/dev/null | grep -c 'comma-separated)')
check "csv expression matrix header parsed" "1" "$got"

printf '\n%d passed, %d failed\n' "$pass" "$fail"
[ "$fail" -eq 0 ]
