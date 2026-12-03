CC = gcc
CPPFLAGS = -D_POSIX_C_SOURCE=200809L
CFLAGS = -O3 -march=native -std=c11 -Wall -Wextra -Wpedantic -ffp-contract=off
LDLIBS = -lm
OMPFLAGS = -fopenmp
RESULTS ?= results/experiment
INPUT ?= original/galaxy/galaxy.in
ARGS ?=

.PHONY: all original run-seq run-omp validate benchmark figures environment print-config clean

all: bin/galaxy_seq bin/galaxy_omp

bin:
	mkdir -p bin

bin/galaxy_seq: src/barnes_hut.c src/barnes_hut.h | bin
	$(CC) $(CPPFLAGS) $(CFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)

bin/galaxy_omp: src/barnes_hut.c src/barnes_hut.h | bin
	$(CC) $(CPPFLAGS) $(CFLAGS) $(OMPFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)

run-seq: bin/galaxy_seq
	./bin/galaxy_seq $(ARGS) "$(INPUT)"

run-omp: bin/galaxy_omp
	./bin/galaxy_omp $(ARGS) "$(INPUT)"

original: bin/galaxy_original

bin/galaxy_original: original/galaxy/barnes_hut.c original/galaxy/barnes_hut.h | bin
	$(CC) $(CPPFLAGS) $(CFLAGS) $< -o $@ $(LDFLAGS) $(LDLIBS)

validate: all original
	bash scripts/validate.sh

benchmark: all
	bash scripts/benchmark.sh

figures:
	awk -f scripts/plot.awk "$(RESULTS)/summary.csv" > "$(RESULTS)/figures.svg"

environment:
	bash scripts/environment.sh

print-config:
	@printf '%s\n' 'CC=$(CC)' 'CPPFLAGS=$(CPPFLAGS)' 'CFLAGS=$(CFLAGS)' 'OMPFLAGS=$(OMPFLAGS)' 'LDFLAGS=$(LDFLAGS)' 'LDLIBS=$(LDLIBS)'

clean:
	rm -f bin/galaxy_seq bin/galaxy_omp bin/galaxy_original
