#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
observed=$(chain_run/remaining_rank pair 17 6 7 < bench/canonical-fixture.d6)
expected='parents 1
numerator 283158776052939948848752264303104
denominator 1'
test "$observed" = "$expected"
printf '%s\n' "$observed"
