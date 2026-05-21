# Drive presets

Call `apply_drive_preset(params, plasma, name)` from code or CLI:

```bash
./build/demoexcimer --preset=discharge_krf --conservation-smoke=100
```

YAML files in this directory mirror preset names for documentation; loading is via CLI/code, not a runtime parser yet.

| Name | Mode |
|------|------|
| `uniform_ac` | UniformAC + optional ECR Bz |
| `discharge_krf` | SelfFieldOnly + electrode BC |
| `ebeam_krf` | ElectronBeamDeposition |
| `gaussian_beam` | GaussianBeam |
