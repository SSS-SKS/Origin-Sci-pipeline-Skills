---
name: origin-sci-pipeline
description: Use for OriginPro plotting, template reuse, editable OPJU updates, cross-project composition and offline OriginSci previews. 用于 Origin 工程绘图、模板复用、跨工程拼版和导出。
---

# OriginSci

Use the skill folder as the working directory. Run subcommands with
`powershell -ExecutionPolicy Bypass -File scripts/invoke_sciorigin.ps1 <subcmd>` on Windows
or `python3 -B scripts/run_pipeline.py <subcmd>` elsewhere. Use `--help` and `list-modes` for installed capabilities.

## Choose the operation

Check the environment with `doctor`. Inspect source columns and units with `inspect <file>`. For an existing config, verify its bindings and go directly to validation.

- New CSV/Excel plot: `init-template chart_grammar --data-contract -o task_config.json`. Replace example mappings with actual columns. For XRD waterfalls, use `waterfall`, `x_window` and verified top-level `reference_sticks`.
- Style only: find assets with `list-templates`, inspect the selected asset, then `extract-style <asset> -o custom_style.json`. Set `style_preset` to that file.
- Reuse layers: `init-template render_template --from <template.otpu> --data <table.csv> -o task_config.json`. Check layer, plot and column bindings.
- Existing project: `inspect-opju <project.opju>` first. Use `audit-opju <path>` for triage. Preserve manual insets and 3D edits. Start with `init-template update_existing --from <project.opju> --data <table.csv> -o task_config.json` and `writeback.enabled: false`.
- Cross-project panels: use `compose_figure`. For exact outer journal widths set `export.crop` to `page`, since `tight_in_page` trims margins.

For paired XPS spectra, follow [native gradients and vertical guides](references/xps_pairs.md) before exporting.

## Protect inputs and verify delivery

Run `validate task_config.json` before `run task_config.json` with matching journal and style options. Use a fresh output directory. Without Origin, add `--skip-origin` to run and label results as offline previews.

Never overwrite raw data. On `ERR_TARGET_EXISTS_PROTECTED`, choose a fresh directory. Only use `--overwrite` for an authorized replacement with backup. For requested project writeback verify the original SHA-256 against `writeback.expected_sha256` before enabling writeback. With `rescale: "preserve"`, require `clipping: "error"`. Stop on any mismatch or clipping failure.

For batches, stage three representative figures (or all if fewer) with `run <config> --stage --batch-id <id>`. Review `_qa_previews/*_diff_1to1.jpg` and `quality_audit.json` for clipping, collisions and scale before staging the remainder. Check the whole batch before authorized `deploy <dir> --batch-id <id>`. Use `rollback <dir> --batch-id <id>` for recovery.

Check result JSON and quality audit. Report an editable project only after `status == "success"`, `execution_mode == "origin_native"`, a nonempty `opju` path and successful reopening of that file. Inspect the preview at final size or disclose skipped visual checks.

For metadata, replicates, fits or rejected writebacks, consult [scientific guardrails](references/scientific_guardrails.md).
