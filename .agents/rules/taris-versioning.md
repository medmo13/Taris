# Taris Agile Versioning & Publication Policy

Every version tag in `Taris` follows strict pre-1.0 incremental numbering until the user explicitly declares a major release:

1. **Publication 1 Development Sprints (`0.0.z` — Third Digit):**
   - Each sprint building the core clean-sheet `FP64` `Taris` single-site scattering engine increments the **third** digit (`v0.0.1`, `v0.0.2`, `v0.0.3`, ...).
   - No `v0.2.0+` research ideas (ASM, GPU/CUDA, `FP16`/`FP32`, Chebyshev $\Sigma_{\mathrm{HL}}$, core-jumping, $R$-matrix, FMM) may be added during `0.0.z`.
2. **Publication 1 Release (`v0.1.0` — Middle Digit = 1):**
   - Completion of the full `FP64` single-site scattering engine + 4-tier analytical and cross-code validation benchmark (`MsSpec`, `EDAC`, `MSCD`) is released as **`v0.1.0`**.
3. **Subsequent Idea Publications (`v0.2.0`, `v0.3.0`, ... — Middle Digit):**
   - Each follow-up idea and standalone paper increments the **middle** digit (with any intermediate dev sprints in `0.x.1`, `0.x.2`, ... before tagging `v0.(x+1).0`).
4. **Major Release Gate (`v1.0.0+` — First Digit):**
   - **Never** bump to `v1.0.0` (or `v2.0.0`) on your own; a major release happens **only** when the user explicitly says so.
5. **Strict `Taris` Scope & Ideas Compendium Source of Truth:**
   - Ground all `Taris` next-step plans, `v0.2.0+` roadmaps, and publication/thesis proposals strictly in `Taris` and `/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/docs/Taris_Research_Compendium/taris_ideas_compendium.pdf` (`.tex`).
   - Always inspect `taris_ideas_compendium.tex`/`.pdf` before proposing `Taris` research directions so documented ideas and swarm-selected winners are accurately cited and never omitted.
   - Do **not** pull already-completed papers or work from other sessions (e.g., `Edge-DP`, `Vector SVD-Padé`) into `Taris` plans unless the user explicitly asks to reference them.
