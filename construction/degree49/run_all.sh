#!/bin/sh
set -eu
cd "$(dirname "$0")"
gap -q --quitonbreak compute_prime_quotients.g > logs/prime_quotients.log 2>&1
gap -q --quitonbreak run_regressions.g > logs/regressions.log 2>&1
gap -q --quitonbreak run49.g > logs/census49.log 2>&1
gap -q --quitonbreak check_quotient_products.g > logs/product_check.log 2>&1
gap -q --quitonbreak verify_saved49.g > logs/saved_verification.log 2>&1
printf 'All construction and verification commands completed. See logs/.\n'
