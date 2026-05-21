#!/bin/bash
#
# RAII gate: fail if the C++ `new` or `delete` keyword appears outside the
# documented exception zones (src/ui/ for FLTK widgets and src/backend/metal/
# for Obj-C++ method selectors; see CLAUDE.md "RAII policy").
#
# The regex matches the keyword as a word followed by whitespace and an
# identifier, which catches `new Foo`, `new (...) Foo`, `delete x`, `delete[]`.
# It does NOT match Obj-C method selectors like `[device newCommandQueue]`
# because `newCommandQueue` is one identifier (no word boundary between `new`
# and the rest).

set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)
cd "$root"

# Pattern: word-boundary `new` followed by one or more whitespace then an
# identifier or `(` (for placement new). Same for `delete`.
new_pat='\bnew[[:space:]]+([A-Za-z_]|\()'
del_pat='\bdelete\b[[:space:]]*(\[|[A-Za-z_])'

# Allowed paths (FLTK requires `new` for widget construction; Obj-C++ Metal
# code uses `new...` as method selectors which the regex above doesn't catch
# but we exclude the directory anyway to keep noise out).
exclude='^(src/ui/|src/backend/metal/)'

violations=0

scan() {
    local pat="$1"
    local label="$2"
    while IFS= read -r line; do
        # Strip trailing :match content for path comparison
        path="${line%%:*}"
        if [[ "$path" =~ $exclude ]]; then continue; fi
        echo "[$label] $line"
        violations=$((violations + 1))
    done < <(grep -rnE "$pat" src include 2>/dev/null || true)
}

scan "$new_pat" "new"
scan "$del_pat" "delete"

if [ "$violations" -gt 0 ]; then
    echo
    echo "RAII gate: $violations violation(s) found outside src/ui/ and src/backend/metal/."
    echo "Use std::vector / std::unique_ptr / stack allocation instead."
    exit 1
fi

echo "RAII gate: OK (0 new/delete outside documented FLTK + Metal scopes)."
