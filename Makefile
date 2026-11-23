# Variables
CXX = g++
CXXFLAGS = -std=c++20 -pthread
SRC = src/mapReads.cpp src/utils.cpp src/metagenomic.cpp
BIN = classify
ALIGNMENT_SRC = src/seed_alignment.cpp
ALIGNMENT_HDR = src/seed_alignment.h
RUN_SRC = src/exercise2.cpp
RUN_BIN = run
TIEBREAK_SRC = src/tiebreak.cpp src/mapReads.cpp src/utils.cpp $(ALIGNMENT_SRC)
TIEBREAK_BIN = tiebreak
RESULTS_DIR = results
DATA_DIR = data

# Paths and options
REFERENCE = $(DATA_DIR)/1d/references
READS = $(DATA_DIR)/1d/project1d_reads.fasta
K = 12 # 12 for 1d, 11 for 1c
L = 12 # k=l has been best
TK = 28 # seed kmer size for tiebreak
threads = 32
subset = "relevant_genomes.txt"

.PHONY: make clean all run-legacy pipeline run-tiebreak copy zip

make: all

all: $(RUN_BIN) $(BIN) $(TIEBREAK_BIN)

$(RUN_BIN): $(RUN_SRC)
	$(CXX) $(CXXFLAGS) -O3 -o $@ $(RUN_SRC) -Wl,-Bstatic -lz -Wl,-Bdynamic

$(BIN): $(SRC)
	$(CXX) $(CXXFLAGS) -o $(BIN) $(SRC)

$(TIEBREAK_BIN): $(TIEBREAK_SRC) $(ALIGNMENT_HDR)
	$(CXX) $(CXXFLAGS) -o $(TIEBREAK_BIN) $(TIEBREAK_SRC)

clean:
	rm -f $(RUN_BIN) $(BIN) $(TIEBREAK_BIN)
	rm -f $(RESULTS_DIR)/*.csv $(RESULTS_DIR)/*.zip

# run the original positional-argument classifier
run-legacy: $(BIN)
	./$(BIN) $(REFERENCE) $(READS) --k $(K) --l $(L) --threads $(threads) --subset $(subset)

# run classify then tiebreak
pipeline: $(BIN) $(TIEBREAK_BIN)
	./$(BIN) $(REFERENCE) $(READS) --k $(K) --l $(L) --threads $(threads) --subset $(subset)
	./$(TIEBREAK_BIN) $(REFERENCE) $(READS) --predictions $(RESULTS_DIR)/predictions.txt --subset $(subset) --k $(TK) --threads $(threads)

# run tiebreak only (assumes predictions.txt already exists)
run-tiebreak: $(TIEBREAK_BIN)
	./$(TIEBREAK_BIN) $(REFERENCE) $(READS) --predictions $(RESULTS_DIR)/predictions.txt --subset $(subset) --k $(TK) --threads $(threads)

# post-processing predictions
copy: $(RESULTS_DIR)/predictions.txt
	#awk '{NF-=2}1' $< > $(RESULTS_DIR)/predictions_new.txt
	cp $(RESULTS_DIR)/predictions.txt $(RESULTS_DIR)/predictions.csv
	#rm $(RESULTS_DIR)/predictions_new.txt

zip: copy
	cd $(RESULTS_DIR) && zip predictions.zip predictions.csv
	rm $(RESULTS_DIR)/predictions.csv
