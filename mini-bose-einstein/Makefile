# mini-bose-einstein Makefile
CC = gcc
CFLAGS = -std=c11 -Wall -Wextra -O2 -Iinclude
LDFLAGS = -lm

SRC = src/bec_core.c src/bec_gpe.c src/bec_bogoliubov.c src/bec_vortex.c       src/bec_thermodynamics.c src/bec_optical.c src/bec_numerical.c       src/bec_scattering.c
OBJ = $(SRC:.c=.o)

TEST_SRC = tests/test_bec.c
TEST_BIN = tests/test_bec

EX_SRC = examples/ex_harmonic_trap examples/ex_vortex          examples/ex_interference examples/ex_ground_state

.PHONY: all clean test check-lines

all: lib $(TEST_BIN) examples

lib: $(OBJ)
	ar rcs libbec.a $(OBJ)

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

$(TEST_BIN): $(OBJ) tests/test_bec.o
	$(CC) $(CFLAGS) $(OBJ) tests/test_bec.o -o $@ $(LDFLAGS)

tests/%.o: tests/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

examples/ex_harmonic_trap: $(OBJ) examples/ex_harmonic_trap.o
	$(CC) $(CFLAGS) $(OBJ) examples/ex_harmonic_trap.o -o $@ $(LDFLAGS)

examples/ex_vortex: $(OBJ) examples/ex_vortex.o
	$(CC) $(CFLAGS) $(OBJ) examples/ex_vortex.o -o $@ $(LDFLAGS)

examples/ex_interference: $(OBJ) examples/ex_interference.o
	$(CC) $(CFLAGS) $(OBJ) examples/ex_interference.o -o $@ $(LDFLAGS)

examples/ex_ground_state: $(OBJ) examples/ex_ground_state.o
	$(CC) $(CFLAGS) $(OBJ) examples/ex_ground_state.o -o $@ $(LDFLAGS)

examples/%.o: examples/%.c include/*.h
	$(CC) $(CFLAGS) -c $< -o $@

examples: $(EX_SRC)

test: $(TEST_BIN)
	./$(TEST_BIN)

check-lines:
	@echo "Total include + src lines:"
	@cat include/*.h src/*.c | wc -l

clean:
	rm -f src/*.o tests/*.o examples/*.o $(TEST_BIN) $(EX_SRC) libbec.a
