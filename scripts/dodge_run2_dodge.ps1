# Run 2: dodging (new way, no pipe) — lone proton self-force measurement
# ~ 500 warmup + 150 cal = 650 steps at ~20ms each ≈ 15-20s GPU + overhead ≈ 30-40s
$env:CFM_F_PAIR = "p"
$env:CFM_D_LONEONLY = "1"
$env:CFM_D_INTAKE = "env1"
$env:CFM_D_DODGE = "1"
$env:CFM_D_PIPE_LANE = "0"
$env:CFM_D_PIPE = ""
$env:CFM_C_LAMBDA = "0.3"
$env:CFM_C_NA = "8000"
$env:CFM_C_H = "0.25"
$env:CFM_C_DT = "0.06"
$env:CFM_F_RD = "6"
$env:CFM_C_SEED = "49344"
$env:CFM_D_CALWARMT = "250"
$env:CFM_D_CALT = "150"
$env:CFM_D_FIXT = "0"
$env:CFM_D_STEPS = "1"
cargo test --release --manifest-path rust/Cargo.toml --features gpu report_deuteron -- --ignored --nocapture 2>&1 | Tee-Object -FilePath comparison_run2_dodge.txt