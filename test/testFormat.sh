#!/bin/bash
#check that genotype likelihood tables in a wrong format are rejected with an error

PRG=../distAngsd
D=$(mktemp -d) || exit 1
trap 'rm -rf "$D"' EXIT
RVAL=0

#usage: accept/reject "expected text" options
run(){
    WANT=$1; TXT=$2; shift 2
    OUT=$($PRG "$@" -o "$D/log" 2>&1); RC=$?
    if [ $WANT = accept ]; then [ $RC -eq 0 ]; else [ $RC -eq 255 ]; fi
    if [ $? -eq 0 ] && echo "$OUT" | grep -aqF -- "$TXT"; then
        echo "$WANT $TXT: OK"
    else
        echo "$WANT $TXT: FAILED (exit code $RC)"; echo "$OUT"; RVAL=1
    fi
}

echo "Testing genotype likelihood input formats"
gzip -dc test_nbin.txt.gz > $D/ok.txt
gzip -dc test_bin > $D/ok.bin
awk 'BEGIN{OFS="\t"}{for(i=1;i<=NF;i++) $i=sprintf("%f",log($i)); print}' $D/ok.txt > $D/log.txt
awk '{print "chr1\t" NR "\t" $0}' $D/ok.txt > $D/pos.txt
(echo "marker	allele1	allele2	Ind0	Ind0	Ind0	Ind1	Ind1	Ind1"; cut -f1-9 $D/ok.txt) > $D/beagle.txt
sed '5s/^[^	]*/NA/' $D/ok.txt > $D/na.txt
sed '5s/^[^	]*/nan/' $D/ok.txt > $D/nan.txt
head -c 1000 $D/ok.bin > $D/short.bin
(head -c 160 $D/ok.bin; for i in 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20; do printf '\0\0\0\0\0\0\360\277'; done) > $D/log.bin
: > $D/empty

run accept "Estimated t" -inglf $D/ok.txt -inbin 0
run accept "Estimated t" -inglf $D/ok.bin -inbin 1
run reject "log likelihoods" -inglf $D/log.txt -inbin 0
run reject "log likelihoods" -inglf $D/log.bin -inbin 1
run reject "has 22 tab-separated columns" -inglf $D/pos.txt -inbin 0
run reject "has 9 tab-separated columns" -inglf $D/beagle.txt -inbin 0
run reject "is not a number" -inglf $D/na.txt -inbin 0
run reject "not a finite number" -inglf $D/nan.txt -inbin 0
run reject "use -inbin 0" -inglf $D/ok.txt -inbin 1
run reject "tab-separated columns" -inglf $D/ok.bin -inbin 0
run reject "does not match 20 values" -inglf $D/short.bin -inbin 1
run reject "no data" -inglf $D/empty -inbin 0
run reject "no data" -inglf $D/empty -inbin 1
run reject "from 0 to 255" -inglf $D/ok.txt -inbin 0 -inuchar 1
exit $RVAL
