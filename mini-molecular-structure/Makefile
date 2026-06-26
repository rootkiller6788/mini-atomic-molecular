CC = gcc
CFLAGS = -Wall -Wextra -O2 -std=c99 -I./include
LDFLAGS = -lm

SRCS = src/molecular_basis.c src/molecular_potential.c src/molecular_quantum.c src/molecular_spectroscopy.c src/molecular_huckel.c src/molecular_symmetry.c src/molecular_dynamics.c
OBJS = $(SRCS:.c=.o)

.PHONY: all clean test examples

all: libmoleculestructure.a

libmoleculestructure.a: $(OBJS)
	ar rcs $@ $(OBJS)

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

test: libmoleculestructure.a tests/test_main.c
	$(CC) $(CFLAGS) tests/test_main.c -L. -lmoleculestructure -lm -o test_runner
	./test_runner

examples: libmoleculestructure.a
	$(CC) $(CFLAGS) examples/example_diatomic.c -L. -lmoleculestructure -lm -o example_diatomic
	$(CC) $(CFLAGS) examples/example_huckel.c -L. -lmoleculestructure -lm -o example_huckel
	$(CC) $(CFLAGS) examples/example_spectroscopy.c -L. -lmoleculestructure -lm -o example_spectroscopy
	$(CC) $(CFLAGS) examples/example_geometry.c -L. -lmoleculestructure -lm -o example_geometry
	@echo Examples compiled successfully.

clean:
	rm -f src/*.o test_runner example_* libmoleculestructure.a
