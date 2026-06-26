# Makefile for mini-cold-atom
# Cold Atom Physics — Laser Cooling, Trapping, BEC, Optical Lattices

CC      = gcc
CFLAGS  = -std=c11 -Wall -Wextra -O2 -g -fopenmp
LDFLAGS = -lm

INCDIR  = include
SRCDIR  = src
TESTDIR = tests
EXAMDIR = examples
BUILDDIR = build

# All source files
SRCS = $(wildcard $(SRCDIR)/*.c)
OBJS = $(patsubst $(SRCDIR)/%.c, $(BUILDDIR)/%.o, $(SRCS))
DEPS = $(wildcard $(INCDIR)/*.h)

# Test source
TEST_SRC  = $(TESTDIR)/test_cold_atom.c
TEST_BIN  = test_cold_atom

# Example sources
EXAM_SRCS = $(wildcard $(EXAMDIR)/*.c)
EXAM_BINS = $(patsubst $(EXAMDIR)/%.c, %, $(EXAM_SRCS))

.PHONY: all clean test examples

all: test examples

# Build directory
$(BUILDDIR):
	mkdir -p $(BUILDDIR)

# Compile source files
$(BUILDDIR)/%.o: $(SRCDIR)/%.c $(DEPS) | $(BUILDDIR)
	$(CC) $(CFLAGS) -I$(INCDIR) -c $< -o $@

# Build test binary
$(TEST_BIN): $(OBJS) $(TEST_SRC)
	$(CC) $(CFLAGS) -I$(INCDIR) $(TEST_SRC) $(OBJS) $(LDFLAGS) -o $@

# Run tests
test: $(TEST_BIN)
	./$(TEST_BIN)

# Build example binaries
examples: $(EXAM_BINS)

laser_cooling_demo: $(OBJS) $(EXAMDIR)/laser_cooling_demo.c
	$(CC) $(CFLAGS) -I$(INCDIR) $(EXAMDIR)/laser_cooling_demo.c $(OBJS) $(LDFLAGS) -o $@

bec_simulation: $(OBJS) $(EXAMDIR)/bec_simulation.c
	$(CC) $(CFLAGS) -I$(INCDIR) $(EXAMDIR)/bec_simulation.c $(OBJS) $(LDFLAGS) -o $@

feshbach_lattice_demo: $(OBJS) $(EXAMDIR)/feshbach_lattice_demo.c
	$(CC) $(CFLAGS) -I$(INCDIR) $(EXAMDIR)/feshbach_lattice_demo.c $(OBJS) $(LDFLAGS) -o $@

# Clean
clean:
	rm -rf $(BUILDDIR) $(TEST_BIN) $(EXAM_BINS)

# Run all examples
run-examples: examples
	@echo "=== Running laser_cooling_demo ==="
	./laser_cooling_demo
	@echo ""
	@echo "=== Running bec_simulation ==="
	./bec_simulation
	@echo ""
	@echo "=== Running feshbach_lattice_demo ==="
	./feshbach_lattice_demo

# Help
help:
	@echo "make              — compile and run tests"
	@echo "make test         — run test suite"
	@echo "make examples     — compile all examples"
	@echo "make run-examples — compile and run all examples"
	@echo "make clean        — remove build artifacts"
