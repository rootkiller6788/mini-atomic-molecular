CC = gcc
CFLAGS = -Wall -Wextra -O2 -std=c99 -Iinclude
LDFLAGS = -lm

SRC = src/qchem_molecule.c src/qchem_basis.c src/qchem_integrals.c src/qchem_scf.c src/qchem_correlation.c src/qchem_dft.c src/qchem_utils.c
OBJ = src/qchem_molecule.o src/qchem_basis.o src/qchem_integrals.o src/qchem_scf.o src/qchem_correlation.o src/qchem_dft.o src/qchem_utils.o
LIB = libqchem.a

.PHONY: all clean test

all: $(LIB)

$(LIB): $(OBJ)
	ar rcs $(LIB) $(OBJ)

src/%.o: src/%.c include/*.h
	$(CC) $(CFLAGS) -c -o $@ $<

test: test_qchem
	./test_qchem

test_qchem: tests/test_qchem.c $(SRC) include/*.h
	$(CC) $(CFLAGS) -o test_qchem tests/test_qchem.c $(SRC) $(LDFLAGS)

clean:
	rm -f src/*.o $(LIB) test_qchem test_qchem.exe
