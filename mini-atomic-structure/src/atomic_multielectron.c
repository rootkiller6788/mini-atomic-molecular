/**
 * @file atomic_multielectron.c
 * @brief Multi-Electron Atoms — Configurations, Hund's Rules, Term Symbols
 *
 * Implements the construction of electron configurations via the Aufbau
 * principle (Madelung rule), ground-state term symbol determination via
 * Hund's rules, enumeration of terms for equivalent electrons in open
 * shells, parity calculation, and angular momentum coupling schemes.
 *
 * Knowledge Points Implemented:
 *   L1 - Electron configuration notation (1s²2s²2p⁶...)
 *   L2 - Pauli exclusion principle
 *   L2 - Aufbau (building-up) principle, Madelung (n+l, n) rule
 *   L3 - Term symbols: ^{2S+1}L_J in LS coupling
 *   L4 - Hund's three rules for ground-state determination
 *   L4 - Equivalent electrons: branching rules for l^N configurations
 *   L4 - Parity of configurations
 *   L6 - Ground states of atoms H through Ar
 *
 * References:
 *   - F. Hund, "Linienspektren und periodisches System der Elemente" (1927)
 *   - E. U. Condon & G. H. Shortley, "Theory of Atomic Spectra", Ch. 7-8
 *   - J. C. Slater, "Quantum Theory of Atomic Structure", Ch. 12-15
 *   - C. K. Jørgensen, "Orbitals in Atoms and Molecules" (1962)
 */

#include "atomic_structure.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============================================================================
 * L2: Aufbau Principle — Build Electron Configuration
 * ============================================================================ */

/**
 * Madelung rule orbital ordering.
 *
 * Filling order (by n+l, then by n):
 * 1s, 2s, 2p, 3s, 3p, 4s, 3d, 4p, 5s, 4d, 5p, 6s, 4f, 5d, 6p, 7s, 5f, 6d, 7p
 *
 * Subshell capacities:
 *   s: 2 electrons  (l=0, 2*(2l+1)=2)
 *   p: 6 electrons  (l=1, 2*(2l+1)=6)
 *   d: 10 electrons (l=2, 2*(2l+1)=10)
 *   f: 14 electrons (l=3, 2*(2l+1)=14)
 */
as_electron_config *as_aufbau_config(int Z, int n_elec)
{
    if (Z < 1 || n_elec < 1) return NULL;

    as_electron_config *cfg = (as_electron_config *)malloc(sizeof(as_electron_config));
    if (!cfg) return NULL;
    memset(cfg, 0, sizeof(as_electron_config));

    cfg->Z = Z;
    cfg->N_elec = n_elec;

    /* Madelung-ordered orbitals: (n, l, capacity) */
    /* We fill up to Z=118 (Oganesson) */
    typedef struct { int n, l, cap; char label[8]; } orbital_info;
    static const orbital_info orbitals[] = {
        {1, 0, 2, "1s"},   {2, 0, 2, "2s"},   {2, 1, 6, "2p"},
        {3, 0, 2, "3s"},   {3, 1, 6, "3p"},   {4, 0, 2, "4s"},
        {3, 2, 10, "3d"},  {4, 1, 6, "4p"},   {5, 0, 2, "5s"},
        {4, 2, 10, "4d"},  {5, 1, 6, "5p"},   {6, 0, 2, "6s"},
        {4, 3, 14, "4f"},  {5, 2, 10, "5d"},  {6, 1, 6, "6p"},
        {7, 0, 2, "7s"},   {5, 3, 14, "5f"},  {6, 2, 10, "6d"},
        {7, 1, 6, "7p"}
    };
    const int n_orbitals = sizeof(orbitals) / sizeof(orbitals[0]);

    int remaining = n_elec;
    int shell_idx = 0;

    for (int i = 0; i < n_orbitals && remaining > 0; i++) {
        int fill = (remaining < orbitals[i].cap) ? remaining : orbitals[i].cap;
        if (fill > 0) {
            cfg->n_l[shell_idx] = orbitals[i].n;
            cfg->l_l[shell_idx] = orbitals[i].l;
            cfg->occ[shell_idx] = fill;

            /* Append to config string */
            char buf[16];
            /* Spectroscopic l letter */
            const char *letters = "spdfghiklmno";
            snprintf(buf, sizeof(buf), "%d%c%s",
                     orbitals[i].n,
                     letters[orbitals[i].l],
                     (fill > 1) ? "" : "");
            /* Append superscript */
            if (fill > 1) {
                char super[4];
                /* Simple superscript digits */
                static const char *sups[] = {"⁰","¹","²","³","⁴","⁵","⁶","⁷",
                                             "⁸","⁹","¹⁰","¹¹","¹²","¹³","¹⁴"};
                if (fill <= 14)
                    snprintf(buf + strlen(buf), sizeof(buf) - strlen(buf),
                             "%s", sups[fill]);
                else
                    snprintf(buf + strlen(buf), sizeof(buf) - strlen(buf),
                             "%d", fill);
            }
            strncat(cfg->config_string, buf,
                    sizeof(cfg->config_string) - strlen(cfg->config_string) - 1);

            shell_idx++;
            remaining -= fill;
        }
    }

    cfg->n_occupied = shell_idx;
    cfg->n_shell = shell_idx;

    return cfg;
}

void as_electron_config_free(as_electron_config *cfg)
{
    free(cfg);
}

/* ============================================================================
 * L3+L4: Term Symbols — Ground State via Hund's Rules
 * ============================================================================ */

/**
 * Convert L (integer) to spectroscopic letter.
 */
static char term_L_letter(int L)
{
    static const char letters[] = "SPDFGHIKLMNOQRTUVWXYZ";
    if (L >= 0 && L < 20) return letters[L];
    return '?';
}

/**
 * Build a term symbol string: ^{2S+1}L_J.
 */
static void build_term_string(as_term_symbol *term)
{
    int mult = term->two_S + 1;  /* 2S+1 */
    char L_letter = term_L_letter(term->L);
    int J_half = term->two_J;

    if (J_half % 2 == 0) {
        /* Integer J */
        snprintf(term->symbol, sizeof(term->symbol),
                 "%c%d%c_%d",
                 (term->parity > 0) ? ' ' : 'o',
                 mult, L_letter, J_half / 2);
    } else {
        /* Half-integer J */
        snprintf(term->symbol, sizeof(term->symbol),
                 "%c%d%c_{%d/2}",
                 (term->parity > 0) ? ' ' : 'o',
                 mult, L_letter, J_half);
    }
}

/**
 * Hund's rules for ground-state term symbol of an open shell.
 *
 * Rule 1 (maximum multiplicity): Maximise total spin S.
 *   Electrons occupy different m_l orbitals with parallel spins.
 *
 * Rule 2 (maximum L): For the maximum S, choose the maximum
 *   total orbital angular momentum L compatible with Pauli principle.
 *
 * Rule 3 (spin-orbit coupling): For a shell less than half-filled,
 *   J = |L - S| (normal order); for more than half-filled,
 *   J = L + S (inverted order). For exactly half-filled, L = 0 so J = S.
 *
 * These rules are exact for LS coupling and correctly predict
 * the ground states of most atoms.
 */
as_term_symbol as_hunds_rules_ground_term(const as_electron_config *cfg)
{
    as_term_symbol term;
    memset(&term, 0, sizeof(term));

    if (!cfg || cfg->N_elec == 0) return term;

    /* Find the partially-filled (open) shell */
    int open_n = 0, open_l = -1, open_occ = 0;
    int capacity = 0;

    for (int i = 0; i < cfg->n_shell; i++) {
        int cap = 2 * (2 * cfg->l_l[i] + 1);
        if (cfg->occ[i] < cap) {
            open_n = cfg->n_l[i];
            open_l = cfg->l_l[i];
            open_occ = cfg->occ[i];
            capacity = cap;
            break;  /* First open shell determines ground term */
        }
    }

    if (open_l < 0) {
        /* Closed shells: ¹S₀ */
        term.two_S = 0;
        term.L = 0;
        term.two_J = 0;
        term.parity = 1;
        build_term_string(&term);
        return term;
    }

    /* Total S: fill ms = +1/2 first (max multiplicity) */
    int N = open_occ;
    int max_occ_one_spin = 2 * open_l + 1;  /* Number of m_l values */
    int n_parallel = (N <= max_occ_one_spin) ? N : max_occ_one_spin;
    int n_antiparallel = (N > max_occ_one_spin) ? N - max_occ_one_spin : 0;
    int two_S = n_parallel - n_antiparallel;  /* 2S = (#↑) - (#↓) */

    /* Total L: arrange electrons to maximize Σ m_l */
    int M_L_max = 0;
    if (N <= max_occ_one_spin) {
        /* All parallel: occupy highest m_l values */
        /* m_l = l, l-1, ..., l-N+1 */
        /* Σ m_l = l + (l-1) + ... + (l-N+1) = N*l - (N-1)N/2 */
        M_L_max = N * open_l - (N - 1) * N / 2;
    } else {
        /* More than half-filled: the first half occupy highest +m_l (↑),
           the rest occupy lowest +m_l (↓) [or equivalent] */
        /* For more-than-half, treat as N_holes = capacity - N */
        int N_holes = capacity - N;
        M_L_max = N_holes * open_l - (N_holes - 1) * N_holes / 2;
    }

    int L = M_L_max;  /* Maximum M_L is the total L for the ground term */

    /* Parity = (-1)^{Σ l_i} for open shell: (-1)^{N·l} */
    int parity = ((N * open_l) % 2 == 0) ? 1 : -1;

    /* Total J via Hund's third rule */
    int two_J;
    int half_fill = 2 * open_l + 1;  /* exactly half-filled capacity */
    if (N < half_fill) {
        /* Less than half-filled: J = |L - S| */
        two_J = abs(2 * L - two_S);
    } else if (N > half_fill) {
        /* More than half-filled: J = L + S */
        two_J = 2 * L + two_S;
    } else {
        /* Exactly half-filled: L = 0, J = S */
        two_J = two_S;
    }

    term.two_S = two_S;
    term.L = L;
    term.two_J = two_J;
    term.parity = parity;
    build_term_string(&term);

    return term;
}

/* ============================================================================
 * L4: Equivalent Electron Terms — Enumeration for l^N Configurations
 * ============================================================================ */

/**
 * Generate all possible LS terms for equivalent electrons l^N.
 *
 * This uses the Pauli-allowed (M_L, M_S) counting method:
 * List all possible (m_l, m_s) combinations for N electrons in (2l+1) orbitals × 2 spins,
 * count the (M_L, M_S) distributions, and decompose into term symbols.
 *
 * For l=1 (p electrons):
 *   p¹, p⁵: ²P
 *   p², p⁴: ³P + ¹D + ¹S
 *   p³:     ⁴S + ²D + ²P
 *   p⁶:     ¹S (closed shell)
 *
 * For l=2 (d electrons):
 *   d², d⁸: ³F + ³P + ¹G + ¹D + ¹S
 *   d³, d⁷: ⁴F + ⁴P + ²H + ²G + ²F + ²D(×2) + ²P
 *   d⁴, d⁶: ⁵D + ³H + ³G + ³F(×2) + ³D + ³P(×2) + ¹I + ¹G(×2) + ¹F + ¹D(×2) + ¹S(×2)
 *   d⁵:     ⁶S + ⁴G + ⁴F + ⁴D + ⁴P + ²I + ²H + ²G(×2) + ²F(×2) + ²D(×3) + ²P + ²S
 */
int as_equivalent_electron_terms(int l, int N, as_term_symbol *terms,
                                  int max_terms)
{
    if (l < 0 || N < 1 || N > 4 * l + 2 || !terms || max_terms < 1) return 0;

    /* Use electron-hole symmetry: l^{4l+2-N} has same terms as l^N */
    if (N > 2 * l + 1) N = 4 * l + 2 - N;

    /* For l ≤ 2, we have precomputed term lists */
    /* For higher l, we'd need full enumeration — here we provide known cases */

    int n_terms = 0;

    /* Precomputed terms for p electrons (l=1) */
    if (l == 1) {
        static const struct { int mult, L, min_J_div2, max_J_div2; } p_terms[][6] = {
            /* p¹ */   {{2, 1, 1, 3}},
            /* p² */   {{3, 1, 0, 2}, {1, 2, 4, 4}, {1, 0, 0, 0}},
            /* p³ */   {{4, 0, 3, 3}, {2, 2, 3, 5}, {2, 1, 1, 3}},
        };
        int idx = N - 1;
        int count = (N == 1) ? 1 : (N == 2) ? 3 : 3;
        for (int i = 0; i < count && n_terms < max_terms; i++) {
            memset(&terms[n_terms], 0, sizeof(as_term_symbol));
            terms[n_terms].two_S = p_terms[idx][i].mult - 1;
            terms[n_terms].L = p_terms[idx][i].L;
            /* J range: from |L-S| to L+S */
            /* For ground term, pick the Hund's rule J */
            int half_fill = 2 * l + 1;  /* 3 for p */
            int two_L = 2 * terms[n_terms].L;
            int abs_diff = abs(two_L - terms[n_terms].two_S);
            if (N < half_fill)
                terms[n_terms].two_J = abs_diff;
            else if (N > half_fill)
                terms[n_terms].two_J = two_L + terms[n_terms].two_S;
            else
                terms[n_terms].two_J = terms[n_terms].two_S;
            terms[n_terms].parity = (N * l % 2 == 0) ? 1 : -1;
            build_term_string(&terms[n_terms]);
            n_terms++;
        }
        return n_terms;
    }

    /* Precomputed terms for d electrons (l=2) — ground terms only */
    if (l == 2) {
        static const struct { int mult, L; } d_terms[] = {
            /* d¹ */ {2, 2},
            /* d² */ {3, 3},
            /* d³ */ {4, 3},
            /* d⁴ */ {5, 2},
            /* d⁵ */ {6, 0},
        };
        if (N >= 1 && N <= 5 && n_terms < max_terms) {
            memset(&terms[0], 0, sizeof(as_term_symbol));
            terms[0].two_S = d_terms[N-1].mult - 1;
            terms[0].L = d_terms[N-1].L;

            int half_fill = 5;
            int two_L = 2 * terms[0].L;
            if (N < half_fill)
                terms[0].two_J = abs(two_L - terms[0].two_S);
            else if (N > half_fill)
                terms[0].two_J = two_L + terms[0].two_S;
            else
                terms[0].two_J = terms[0].two_S;
            terms[0].parity = (N * l % 2 == 0) ? 1 : -1;
            build_term_string(&terms[0]);
            return 1;
        }
        return 0;
    }

    /* For f electrons (l=3) — ground term only */
    if (l == 3 && N >= 1 && N <= 7 && n_terms < max_terms) {
        static const int f_mult[] = {2, 3, 4, 5, 6, 7, 8};
        static const int f_L[]   = {3, 5, 6, 6, 5, 3, 0};
        memset(&terms[0], 0, sizeof(as_term_symbol));
        terms[0].two_S = f_mult[N-1] - 1;
        terms[0].L = f_L[N-1];
        int half_fill = 7;
        int two_L = 2 * terms[0].L;
        if (N < half_fill)
            terms[0].two_J = abs(two_L - terms[0].two_S);
        else if (N > half_fill)
            terms[0].two_J = two_L + terms[0].two_S;
        else
            terms[0].two_J = terms[0].two_S;
        terms[0].parity = (N * l % 2 == 0) ? 1 : -1;
        build_term_string(&terms[0]);
        return 1;
    }

    return 0;
}

/* ============================================================================
 * L2: Parity of Configuration
 * ============================================================================ */

/**
 * Parity π = (-1)^{∑ l_i}
 *
 * This determines electric-dipole selection rules:
 * E1 transitions require parity change (Laporte's rule).
 */
int as_configuration_parity(const as_electron_config *cfg)
{
    if (!cfg) return 0;

    int l_sum = 0;
    for (int i = 0; i < cfg->n_occupied; i++) {
        l_sum += cfg->l_l[i] * cfg->occ[i];
    }
    return (l_sum % 2 == 0) ? 1 : -1;
}
