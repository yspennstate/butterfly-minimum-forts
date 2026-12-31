#!/bin/sh
# Reproduces output.txt.
c++ -O3 -std=c++17 check_forts.cpp -o check_forts
c++ -O3 -std=c++17 qary.cpp -o qary
echo "== minimum forts and forts of size f_n+2"
for n in 1 2 3 4 5 6 7 8; do ./check_forts $n 2; done
echo "== inclusion-minimal forts of size at most f_n+4"
for n in 4 5 6 7; do ./check_forts $n 4 | grep -E "^n=|minimal forts"; done
echo "== q-ary butterflies"
for a in "3 1 3" "3 2 6" "3 3 9" "3 4 18" "3 5 27" "4 2 7" "4 3 12" "4 4 27" "5 3 14"; do ./qary $a; done
