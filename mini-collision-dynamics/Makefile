# Makefile — mini-collision-dynamics
#
# Targets:
#   make          — build all (library, test, examples)
#   make test     — build and run tests
#   make examples — build examples
#   make clean    — remove build artifacts
#   make all      — build everything and run tests

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -g
LDFLAGS  = -lm

SRC_DIR  = src
INC_DIR  = include
TST_DIR  = tests
EXA_DIR  = examples
BLD_DIR  = build

# Source files
SRCS = $(SRC_DIR)/collision_core.c \
       $(SRC_DIR)/classical_scattering.c \
       $(SRC_DIR)/quantum_scattering.c \
       $(SRC_DIR)/resonance_scattering.c \
       $(SRC_DIR)/molecular_collisions.c \
       $(SRC_DIR)/phase_shifts.c

OBJS = $(patsubst $(SRC_DIR)/%.c, $(BLD_DIR)/%.o, $(SRCS))

# Test
TEST_SRC  = $(TST_DIR)/test_collision.c
TEST_EXE  = $(BLD_DIR)/test_collision

# Examples
EXAMPLES = $(BLD_DIR)/example_quantum_scattering \
           $(BLD_DIR)/example_resonance \
           $(BLD_DIR)/example_molecular_collisions \
           $(BLD_DIR)/example_classical_scattering

# ============================================================================
# Default target
# ============================================================================

all: test examples

# ============================================================================
# Build directory
# ============================================================================

$(BLD_DIR):
	mkdir -p $(BLD_DIR)

# ============================================================================
# Object files
# ============================================================================

$(BLD_DIR)/%.o: $(SRC_DIR)/%.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) -c $< -o $@

# ============================================================================
# Test executable
# ============================================================================

$(TEST_EXE): $(OBJS) $(TEST_SRC) | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $(TEST_SRC) $(OBJS) $(LDFLAGS) -o $@

test: $(TEST_EXE)
	@echo "=== Running test suite ==="
	./$(TEST_EXE)

# ============================================================================
# Example executables
# ============================================================================

$(BLD_DIR)/example_quantum_scattering: $(OBJS) $(EXA_DIR)/example_quantum_scattering.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $(EXA_DIR)/example_quantum_scattering.c $(OBJS) $(LDFLAGS) -o $@

$(BLD_DIR)/example_resonance: $(OBJS) $(EXA_DIR)/example_resonance.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $(EXA_DIR)/example_resonance.c $(OBJS) $(LDFLAGS) -o $@

$(BLD_DIR)/example_molecular_collisions: $(OBJS) $(EXA_DIR)/example_molecular_collisions.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $(EXA_DIR)/example_molecular_collisions.c $(OBJS) $(LDFLAGS) -o $@

$(BLD_DIR)/example_classical_scattering: $(OBJS) $(EXA_DIR)/example_classical_scattering.c | $(BLD_DIR)
	$(CC) $(CFLAGS) -I$(INC_DIR) $(EXA_DIR)/example_classical_scattering.c $(OBJS) $(LDFLAGS) -o $@

examples: $(EXAMPLES)

# ============================================================================
# Utility targets
# ============================================================================

lines:
	@echo "=== Line count: include/ + src/ (C files only) ==="
	@wc -l $(INC_DIR)/*.h $(SRC_DIR)/*.c | tail -1

clean:
	rm -rf $(BLD_DIR)

distclean: clean
	rm -f *~

rebuild: clean all

.PHONY: all test examples clean distclean rebuild lines
