# Default FASTA file if not provided via command line
ARGS ?= data/ZymoData/ideal.fasta

# Root paths
VCPKG_DIR = vcpkg/installed/x64-linux
CBL_DIR = CBL/target/release
GTEST_DIR = $(HOME)/googletest


# Compiler & Flags

CXX = g++
CXXFLAGS = -std=c++20 -Wall -Wextra \
	 -Isrc -Iinclude -I$(VCPKG_DIR)/include -O3 -mavx2


LDFLAGS = -L$(CBL_DIR) -lcbl \
		  -L$(VCPKG_DIR)/lib \
		  -labsl_hash \
		  -labsl_city \
		  -labsl_low_level_hash \
		  -labsl_raw_hash_set \
		  -labsl_log_internal_check_op \
		  -labsl_raw_logging_internal \
		  -labsl_log_severity \
		  -labsl_base \
		  -labsl_throw_delegate


# Build Targets


OUT = cbl_cbg
SRC = src/aligner.cpp src/cbl.cpp src/deBruijnGraph.cpp src/utils.cpp

all: $(OUT)

$(OUT): src/main.cpp 
	@$(CXX) $(CXXFLAGS) -o cbl_dbg src/main.cpp $(SRC)  \
	-Wl,-rpath,$(CBL_DIR) $(LDFLAGS)

run: all
	@LD_LIBRARY_PATH=$(CBL_DIR) ./$(OUT) $(ARGS)


# Benchmark Targets
BENCHMARK_DIR = benchmarks
BENCHMARK_SRC = $(wildcard $(BENCHMARK_DIR)/*_benchmark.cpp)
BENCHMARK_BINS = $(patsubst $(BENCHMARK_DIR)/%_benchmark.cpp,benchmark_%,$(BENCHMARK_SRC))
BENCHMARK_DEPS = $(filter-out src/main.cpp, $(wildcard src/*.cpp))

%_benchmark: $(BENCHMARK_DIR)/%_benchmark.cpp $(BENCHMARK_DEPS)
	@$(CXX) $(CXXFLAGS) $^ -o $@ -pthread $(LDFLAGS)


benchmarks: $(BENCHMARK_BINS)


benchmark_%: %_benchmark
	@LD_LIBRARY_PATH=$(CBL_DIR) ./$(filter %_benchmark, $^) $(ARGS)


benchmark_all: benchmark
	@for bin in $(BENCHMARK_BINS); do \
		echo "Running $$bin..."; \
		LD_LIBRARY_PATH=$(CBL_DIR) stdbuf -oL ./$$bin || exit 1; \
	done


# Test Targets

GTEST_INC = -I$(GTEST_DIR)/googletest/include
GTEST_LIB = -L$(GTEST_DIR)/build/lib


TEST_SRC = $(wildcard tests/*_test.cpp)
TEST_BINS = $(patsubst tests/%_test.cpp,%_test,$(TEST_SRC))
TEST_DEPS = $(filter-out src/main.cpp, $(wildcard src/*.cpp))

%_test: tests/%_test.cpp $(TEST_DEPS)
	@$(CXX) $(CXXFLAGS) $(GTEST_INC) $^ -o $@ $(GTEST_LIB) -lgtest -lgtest_main -pthread $(LDFLAGS)


tests: $(TEST_BINS)


test_%: %_test
	@LD_LIBRARY_PATH=$(CBL_DIR) ./$(filter %_test, $^) $(ARGS)


test_all: $(TEST_BINS)
	@for bin in $(TEST_BINS); do \
		echo "Running $$bin..."; \
		LD_LIBRARY_PATH=$(CBL_DIR) stdbuf -oL ./$$bin || exit 1; \
	done

clean:
	@echo "Cleaning up generated files..."
	@for bin in $(OUT) $(TEST_BINS) $(BENCHMARK_BINS) cbl_dbg; do \
		if [ -f "$$bin" ]; then \
			echo "  removing $$bin"; \
			rm -f "$$bin"; \
		fi; \
	done
	@echo "Cleanup complete."

