-- Fifth test library: a copy of the demo library (string IDs) with reactivity
-- ratios, the optional table of ordered molecule pairs.
-- A database cannot be copied by a session connected to it, so connect elsewhere first.
\c postgres;
CREATE DATABASE test_reactivity TEMPLATE demo_data;
\c test_reactivity;

CREATE TABLE public.reactivity_ratio (
    m1 text NOT NULL REFERENCES public.molecule(molecule_id),
    m2 text NOT NULL REFERENCES public.molecule(molecule_id),
    ln_r double precision NOT NULL,
    PRIMARY KEY (m1, m2),
    CHECK (m1 <> m2)
);
CREATE INDEX reactivity_ratio_m2_idx ON public.reactivity_ratio (m2);

-- Molecules 1 to 8, both directions of every pair, with ln r = (i - 2j) / 10
-- for the pair (aryl-i, aryl-j). The row (aryl-8, aryl-7) is left out, so that
-- pair has one direction only. Molecules 9 and 10 have no ratios.
INSERT INTO public.reactivity_ratio
    SELECT 'aryl-' || i, 'aryl-' || j, (i - 2 * j) / 10.0
    FROM generate_series(1, 8) AS i, generate_series(1, 8) AS j
    WHERE i <> j AND NOT (i = 8 AND j = 7);
