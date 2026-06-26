# Makefile — mini-spectroscopy
# Reference: MIT 8.421, Bernath (2020), Hollas (2004)

CC       = gcc
CFLAGS   = -std=c11 -Wall -Wextra -O2 -march=native -Iinclude
LDFLAGS  = -lm
BUILD    = build

CORE_SRC    = src/spectroscopy_core.c
LINE_SRC    = src/spectroscopy_line.c
LM_SRC      = src/spectroscopy_light_matter.c
ZS_SRC      = src/spectroscopy_zeeman_stark.c
VIB_SRC     = src/spectroscopy_vibronic.c
RAMAN_SRC   = src/spectroscopy_raman.c
FLUOR_SRC   = src/spectroscopy_fluorescence.c

SRCS = $(CORE_SRC) $(LINE_SRC) $(LM_SRC) $(ZS_SRC) $(VIB_SRC) \
       $(RAMAN_SRC) $(FLUOR_SRC)

OBJS = $(SRCS:src/%.c=$(BUILD)/%.o)

LIB = $(BUILD)/libspectroscopy.a

TEST_SRC = tests/test_spectroscopy.c
TEST_EXE = $(BUILD)/test_spectroscopy.exe

EXAMPLES = $(BUILD)/example_beer_lambert.exe \
           $(BUILD)/example_rabi_fluorescence.exe \
           $(BUILD)/example_raman_spectrum.exe \
           $(BUILD)/example_zeeman_hydrogen.exe \
           $(BUILD)/example_rovibrational.exe

DEMO_EXE = $(BUILD)/demo_spectrum.exe
BENCH_EXE = $(BUILD)/bench_spectroscopy.exe

.PHONY: all test examples demo bench clean check-lines

all: $(LIB) $(TEST_EXE) examples

$(BUILD)/%.o: src/%.c include/%.h
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) -c $< -o $@

$(LIB): $(OBJS)
	ar rcs $@ $^

$(TEST_EXE): $(TEST_SRC) $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

test: $(TEST_EXE)
	@echo "=== Running mini-spectroscopy Test Suite ==="
	@$(TEST_EXE)
	@echo "=== Test Complete ==="

$(BUILD)/example_beer_lambert.exe: examples/example_beer_lambert.c $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

$(BUILD)/example_rabi_fluorescence.exe: examples/example_rabi_fluorescence.c $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

$(BUILD)/example_raman_spectrum.exe: examples/example_raman_spectrum.c $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

$(BUILD)/example_zeeman_hydrogen.exe: examples/example_zeeman_hydrogen.c $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

$(BUILD)/example_rovibrational.exe: examples/example_rovibrational.c $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

examples: $(EXAMPLES)

$(DEMO_EXE): demos/demo_spectrum.c $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

demo: $(DEMO_EXE)

$(BENCH_EXE): benches/bench_spectroscopy.c $(LIB)
	@mkdir -p $(BUILD)
	$(CC) $(CFLAGS) $< -Iinclude -L$(BUILD) -lspectroscopy $(LDFLAGS) -o $@

bench: $(BENCH_EXE)
	@$(BENCH_EXE)

check-lines:
	@echo "=== Line count check ==="
	@echo "include/ files:" && cat include/*.h | wc -l
	@echo "src/ C files:" && cat src/*.c | wc -l
	@echo "Total include+src:" && bash -c 'cat include/*.h src/*.c | wc -l'

clean:
	rm -rf $(BUILD)

rebuild: clean all test
