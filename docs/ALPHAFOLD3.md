# Running AlphaFold 3 for this benchmark (AlphaFold Server)

The AlphaFold 3 model weights are only released by Google DeepMind on request
and need a large GPU. Google DeepMind also runs the same model as a free web
service, the **AlphaFold Server**, which is what this benchmark uses.

## What AlphaFold 3 is given

For each of the 100 benchmark pairs, one job:

* the **mutant sequence** (wild-type sequence with the one substitution);
* the **wild-type crystal structure as a template** (`templates` field), so
  AlphaFold 3 gets the same information as every other method:
  "wild-type structure + mutation";
* the server's own template search is limited (`maxTemplateDate`) to the day
  before the mutant sequence was first deposited in the PDB, so AlphaFold 3
  cannot simply copy the experimental mutant structure;
* a fixed seed (`2027`), so the run can be repeated.

The job files are already made: `results/alphafold3_server_jobs/`
(5 files x 20 jobs, plus a one-job test file). They were created by
`python scripts/08_alphafold3_server.py prepare`.

## Steps

1. Sign in at <https://alphafoldserver.com> with a Google account and accept the terms.
2. Click **Upload JSON** and choose `af3_server_TEST_single_job.json`.
   Run it and check that it finishes. If the upload is refused, send the
   error message so the file format can be fixed.
3. Upload `af3_server_batch_01.json`. The 20 jobs appear as drafts. Open
   each draft and press **Continue and preview job** then **Confirm and
   submit job**. The server has a daily job quota (shown on the page), so
   the 100 jobs may need a few days. Continue with batches 02-05.
4. When a job is finished, open it and press **Download**. Put all the
   downloaded `.zip` files (do not rename them) in
   `results/alphafold3_server_downloads/`.
5. Run
   ```
   python scripts/08_alphafold3_server.py import
   python scripts/09_evaluate.py
   python scripts/11_analysis.py
   ```
   The importer takes model 0 (AlphaFold's top-ranked model) of each job and
   writes it to `results/predictions/alphafold3/<pair_id>.pdb`. The analysis
   then adds AlphaFold 3 to every table and figure automatically. Until all
   100 jobs are back, AlphaFold 3 is reported on the pairs it has finished
   (`results/tables/partial_alphafold3.md`).

## Notes

* AlphaFold 3 was trained on PDB structures released up to 30 September 2021.
  Some experimental mutant structures in the benchmark are older than that,
  so AlphaFold 3 may have seen them during training. The analysis therefore
  also reports results only for mutants released after that date
  (`results/tables/after_af3_training_cutoff.md`).
* The AlphaFold Server terms do not allow automated submission, so jobs are
  submitted by hand.
