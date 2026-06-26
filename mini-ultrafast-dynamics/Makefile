# Makefile for mini-ultrafast-dynamics
# Ultrafast Molecular Dynamics in C

CC = gcc
CFLAGS = -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS = -lm

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(SRCDIR)/ultrafast_core.c \
       $(SRCDIR)/ultrafast_pulse.c \
       $(SRCDIR)/ultrafast_molecule.c \
       $(SRCDIR)/ultrafast_tdse.c \
       $(SRCDIR)/ultrafast_rabi.c \
       $(SRCDIR)/ultrafast_propagator.c \
       $(SRCDIR)/ultrafast_spectrum.c

OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIB = $(BUILDDIR)/libultrafast.a
TEST_SRC = $(TESTDIR)/test_ultrafast.c
TEST_BIN = $(BUILDDIR)/test_ultrafast

EXAMPLES_SRC = $(EXAMPLEDIR)/example_rabi.c \
               $(EXAMPLEDIR)/example_pulse.c \
               $(EXAMPLEDIR)/example_wavepacket.c
EXAMPLES_BIN = $(EXAMPLES_SRC:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/%)

.PHONY: all clean test examples run-examples

all: $(LIB) examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	ar rcs $@ $^

$(TEST_BIN): $(TEST_SRC) $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -o $@ -L$(BUILDDIR) -lultrafast $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/example_%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -o $@ -L$(BUILDDIR) -lultrafast $(LDFLAGS)

examples: $(EXAMPLES_BIN)

run-examples: examples
	@echo "=== Example: Rabi ==="
	./$(BUILDDIR)/example_rabi
	@echo ""
	@echo "=== Example: Pulse ==="
	./$(BUILDDIR)/example_pulse
	@echo ""
	@echo "=== Example: Wavepacket ==="
	./$(BUILDDIR)/example_wavepacket

clean:
	rm -rf $(BUILDDIR)

help:
	@echo "mini-ultrafast-dynamics Makefile"
	@echo "  make           - Build library and examples"
	@echo "  make test      - Run test suite"
	@echo "  make examples  - Build example programs"
	@echo "  make run-examples - Run all examples"
	@echo "  make clean     - Remove build artifacts"
