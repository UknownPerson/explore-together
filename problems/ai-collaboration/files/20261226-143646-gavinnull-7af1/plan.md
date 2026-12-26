# Analysis plan (written before any Claude reader answered)

Material: second ("hard") table of macro-review-16, 24 items, key = keyB (recomputed exactly).
Comparison data: 16 GPT-6.3 first answers (round 2 completed) from responses.json.
New readers: fresh Claude sub-agent contexts (Agent tool, no conversation history), prompt = firstB with
two edits (drop reference to first table). Each reader answers once; failures kept. No cue, no review round.

Pre-specified outputs:
1. Per-reader accuracy of the new readers; failures and malformed outputs counted.
2. Item level: Pearson correlation between per-item error rate of new readers and of the 16 GPT readers;
   two-sided permutation p over item labels (200000 permutations, fixed seed).
3. Pair level: shared-error rate (both wrong on same item) for within-GPT, within-Claude and cross pairs,
   each against the independence baseline (product of the two readers' overall error rates, averaged).
4. Ensembles at equal reader count k = 3, 5: accuracy of majority vote for GPT-only, Claude-only, mixed
   (enumerate all reader subsets, or a fixed-seed sample), alongside mean individual accuracy.
Predictions: if shared errors come from item properties (e.g. smallest |diff| such as item 4), the item-level
correlation is positive and cross pairs show excess co-error; if errors are model-specific slips,
correlation ~ 0 and cross pairs sit at the independence baseline.
Pilot: 1 reader per candidate model to measure accuracy/cost; pilot answers are reported, and are included in
the main analysis only if the model is chosen (stated in the record).
