CC ?= cc
CFLAGS ?= -O3 -Wall

all: build/fp build/distinct

build/fp: src/fp.c
	mkdir -p build && $(CC) $(CFLAGS) -o $@ $<

build/distinct: src/distinct.c
	mkdir -p build && $(CC) $(CFLAGS) -o $@ $<

test: all
	python3 -I tests/run_tests.py

# make verify N=13   (full Kbar + X verification for one n)
verify: all
	tools/verify.sh $(N)

# make verify-range N=12  (n = 2..N; fails unless every n is verified)
verify-range: all
	@for n in $$(seq 2 $(N)); do \
	  tools/verify.sh $$n > /dev/null; \
	  grep -q "^VERIFIED Conj 1.2" results/n$$n.txt || { echo "n=$$n NOT VERIFIED"; exit 1; }; \
	  grep "^VERIFIED Conj 1.2" results/n$$n.txt; \
	done

clean:
	rm -r ./build ./data

.PHONY: all test verify verify-range clean
