-- Fourth test library: the numeric library with `conformer` and `dft_data` provided
-- as views, the shape of a library that combines the tables of other libraries.
CREATE DATABASE test_views TEMPLATE test_numeric;
\c test_views;

ALTER TABLE public.conformer RENAME TO conformer_rows;
CREATE VIEW public.conformer AS SELECT * FROM public.conformer_rows;

ALTER TABLE public.dft_data RENAME TO dft_rows;
CREATE VIEW public.dft_data AS SELECT * FROM public.dft_rows;
