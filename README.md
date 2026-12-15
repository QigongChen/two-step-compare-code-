# Two-step diagnosis on star graphs

Use Python 3.10+ and run from the repository root.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests
python main.py cdr
python main.py cdr --execute
```

The CDR experiment compares two-step diagnosis with and without repair, Chen (2025), and Zhang (2025) on S10. Each of the 20 levels has 10,000 trials by default. Sample 0 to 19 faulty vertices uniformly without replacement, including the target. The two-step structure has 154 vertices and the Chen/Zhang structure has 19, so equal counts give different fault densities. Zhang uses p = f / 19. At the endpoints, the prior determines the prediction. A first-stage failure counts as an error without repair.

See `output/cdr_s10/cdr_percent.csv` for percentages and `counts.csv` for counts and fractions. Rerun the same command to resume. Use a new output directory when changing settings or code.

For a quick check, run `python main.py cdr --repeats 10 --output output/smoke --execute`. See [README.txt](README.txt) for the Chinese guide and legacy experiment commands.
