# Makefile for mini-atomic-structure
# Atomic Structure Computation Library in C

CC = gcc
CFLAGS = -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS = -lm

SRCDIR = src
INCDIR = include
TESTDIR = tests
EXAMPLEDIR = examples
BUILDDIR = build

SRCS = $(SRCDIR)/atomic_hydrogen.c \
       $(SRCDIR)/atomic_angular.c \
       $(SRCDIR)/atomic_fine_hyperfine.c \
       $(SRCDIR)/atomic_multielectron.c \
       $(SRCDIR)/atomic_hartree_fock.c \
       $(SRCDIR)/atomic_transitions.c \
       $(SRCDIR)/atomic_fields.c \
       $(SRCDIR)/atomic_spectra.c

OBJS = $(SRCS:$(SRCDIR)/%.c=$(BUILDDIR)/%.o)
LIB = $(BUILDDIR)/libatomic.a
TEST_SRC = $(TESTDIR)/test_atomic.c
TEST_BIN = $(BUILDDIR)/test_atomic

EXAMPLES_SRC = $(EXAMPLEDIR)/example_hydrogen.c \
               $(EXAMPLEDIR)/example_helium.c \
               $(EXAMPLEDIR)/example_alkali.c \
               $(EXAMPLEDIR)/example_zeeman.c
EXAMPLES_BIN = $(EXAMPLES_SRC:$(EXAMPLEDIR)/%.c=$(BUILDDIR)/%)

.PHONY: all clean test examples run-examples help

all: $(LIB) examples

$(BUILDDIR):
	mkdir -p $(BUILDDIR)

$(BUILDDIR)/%.o: $(SRCDIR)/%.c | $(BUILDDIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	ar rcs $@ $^

$(TEST_BIN): $(TEST_SRC) $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -o $@ -L$(BUILDDIR) -latomic $(LDFLAGS)

test: $(TEST_BIN)
	./$(TEST_BIN)

$(BUILDDIR)/example_%: $(EXAMPLEDIR)/example_%.c $(LIB) | $(BUILDDIR)
	$(CC) $(CFLAGS) $< -o $@ -L$(BUILDDIR) -latomic $(LDFLAGS)

examples: $(EXAMPLES_BIN)

run-examples: examples
	@echo "=== Example: Hydrogen ==="
	./$(BUILDDIR)/example_hydrogen
	@echo ""
	@echo "=== Example: Helium ==="
	./$(BUILDDIR)/example_helium
	@echo ""
	@echo "=== Example: Alkali ==="
	./$(BUILDDIR)/example_alkali
	@echo ""
	@echo "=== Example: Zeeman ==="
	./$(BUILDDIR)/example_zeeman

clean:
	rm -rf $(BUILDDIR)

help:
	@echo "mini-atomic-structure Makefile"
	@echo "  make           - Build library and examples"
	@echo "  make test      - Run test suite"
	@echo "  make examples  - Build example programs"
	@echo "  make run-examples - Run all examples"
	@echo "  make clean     - Remove build artifacts"
