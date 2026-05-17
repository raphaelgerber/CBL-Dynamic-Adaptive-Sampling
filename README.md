# CBL Adaptive Sampling

A C++ command-line toolkit for building and manipulating De Bruijn Graphs using the Conway-Bromage-Lyndon (CBL, https://doi.org/10.1093/bioinformatics/btae217) datastructure as a memory-efficient dynamic k-mer set.

This tool enables dynamic adaptive sampling by analyzing the initial chunk of a read and deciding in real-time whether to insert the read into the graph, based on the current content of the k-mer set.

## Requirements

### General

- Rust nightly 1.77+
- C++20 compatible compiler
- clang
- llvm
- libstdc++-12-dev
- libclang-dev
- Google Abseil
- AVX2 support. The default Makefile uses `-mavx2` for vectorized performance. If your system doesn't support this, you can remove `-mavx2` from `CXXFLAGS` in the Makefile.

### Running Bencharks
- AVX2-capable CPU

### Running Tests
- GoogleTest (expected in ~/googletest/)

## Build
1. Install necessary packages:
```bash
sudo apt update
sudo apt install -y build-essential clang libclang-dev git curl make cmake unzip pkg-config tar zip
```
2. Install latest nightly version (required by the CBL library):
```bash
curl https://sh.rustup.rs -sSf | sh -s -- -y --default-toolchain nightly
source $HOME/.cargo/env
```
3. Clone this repository:
```bash
git clone https://gitlab.ethz.ch/ragerber/cbl_adaptive_sampling.git
cd cbl_adaptive_sampling
```
4. Install Google Abseil through Vcpkg:
```bash
git clone https://github.com/microsoft/vcpkg.git
cd vcpkg
./bootstrap-vcpkg.sh
./vcpkg install abseil
cd ..
```
5. Compile CBL library
```bash
cd CBL
cargo +nightly build --release
cd ..
```
6. Compile cbl_dbg:
```bash
make
```

The default `CXXFLAGS` include `-mavx2` to enable AVX2 vector instructions for faster processing. If your machine does not support AVX2, you'll encounter an error like
```shell
Illegal instruction (core dumped)
```
To fix this:
1. Open the `Makefile`
2. Remove or comment out `-mavx2` from the `CXXFLAGS` line :
```make
CXXFLAGS = -std=c++20 -Wall -Wextra \
	 -Isrc -Iinclude -I$(VCPKG_DIR)/include -O3 # remove -mavx2 if needed
```
7. To run tests, you need to have GoogleTest installed:
```bash
git clone https://github.com/google/googletest.git ~/googletest
cd ~/googletest
cmake -B build
cmake --build build
cd -
```



## CLI Usage

Once compiled, use `./cbl_dbg` with the following commands:

```bash
./cbl_dbg help                               # Show help message
./cbl_dbg size <graphname>                   # Show number of k-mers in the graph
./cbl_dbg create <fasta> <graph> [-v]        # Build graph from FASTA
./cbl_dbg insert <fasta> <graph> [-v]        # Insert reads into an existing graph
./cbl_dbg remove <fasta> <graph> [-v]        # Remove reads from an existing graph
./cbl_dbg merge <graph1> ... <out_graph>     # Merge multiple graphs into one
./cbl_dbg intersect <graph1> ... <out_graph> # Intersect multiple graphs into one
./cbl_dbg align <fasta> <graph>              # Aligns the reads from FASTA to a graph
make clean                                   # remove all compiled binaries
```

The `-v` flag enables verbose output showing progress every 1000 reads.

The CBL De Bruijn Graph is parameterized by:
- `K`: k-mer length (fixed  to 15)
- `PREFIX_BITS`: determines the length of the k-mer prefix (fixed to 14)

While the original CBL library allows you to change `K` and `PREFIX_BITS` at compile time, I chose `K`=15 since it can still represent approximately 1 billion unique k-mers, while still being useful for our sequencing error detection.

## Testing
To run all tests:
```bash
make test_all
```
To run an individual test (e.g. `cbl_test.cpp`):
```bash
make test_cbl
```

## Benchmarking
The following benchmarks can be run without arguments: 
- `errorCorrectionParameters_benchmark.cpp`
- `errorCorrectionScore_benchmark.cpp`
- `pruningEffectZymo_benchmark.cpp`
- `scoreThreshold_benchmark.cpp`.

To run a single benchmark (e.g. `scoreThreshold_benchmark.cpp`):
```shell
make benchmark_scoreThreshold
```
To run `errorCorrectionMemory`:
```bash
./run_memory_test.sh
```
To  run datastructure comparisons:
```bash
./benchmark_datastructures.sh
```


## CBL 
This project makes direct use of the CBL Library

Conway-Bromage-Lyndon (CBL): an exact, dynamic representation of k-mer sets. Martayan, I., Cazaux, B., Limasset, A., and Marchet, C. https://doi.org/10.1093/bioinformatics/btae217

