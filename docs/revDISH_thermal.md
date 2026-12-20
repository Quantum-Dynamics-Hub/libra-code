# revDISH projection and hop acceptance

Updated 2026-12-20; base commit c376833fc4a7f19c8092802f09202902d481cf10.

`decoherence_algo=7` retains the standard multistate projection onto or out of
one selected channel. Projecting out a state retains the normalized complement
superposition. The event sampler and selected-channel clock reset are unchanged.
The Born comparison now uses strict `<`, so a zero-weight state cannot be
selected by a uniform draw of zero.

The dynamics driver rebuilds the density matrices after projection and invokes
the selected bare TSH proposal algorithm. The existing acceptance gate then
uses the incoming active surface and proposed target energies. Option 31 uses
`exp[-(E_target-E_active)/(k_B T)]` uphill, unity downhill or at equal energy,
and the existing cutoff of zero when the exponent exceeds 50. The deprecated `use_boltz_factor` input is unnecessary. For revDISH option 31,
the driver disables legacy proposal weighting internally so that bare schemes
which still read that flag cannot apply a second thermal factor.

On an event step, a rejected switch restores the incoming active label and
collapses the wavefunction onto that state. Its pre-projection phase is retained
when available; otherwise the amplitude is set to one. An accepted switch
retains the projected wavefunction, including a multistate superposition.
No-switch proposals also retain it unless the active amplitude is exactly zero.
In that exceptional case the driver logs a warning identifying the trajectory,
active state and selected channel, and restores the incoming active pure state.
This recovery does not introduce another proposal or acceptance draw.

On non-event steps, ordinary frustrated-hop behavior is unchanged: rejection
does not cause additional collapse. The driver performs its usual final
amplitude/density update and saves the final density for the next FSSH2 step.
No persistent diagnostic variables or shared-Hamiltonian changes are added.
Adiabatic amplitudes and adiabatic active labels (`rep_tdse=rep_sh=1`) are
required. The procedure has no restriction on the number of states and works
with the bare TSH proposal methods handled by the existing driver. Original
DISH (`tsh_method=5`) remains a separate procedure and cannot be combined with
`decoherence_algo=7` under the existing driver rules.

## Source changes

- `dyn_methods_dish.cpp`, `dyn_decoherence.h`: an overload supplies selected
  event channels to the driver. The original five-argument function is retained.
- `Dynamics.cpp`: step-local event channels and pre-projection amplitudes
  support rejected-event collapse and exceptional recovery. No acceptance is
  performed inside the projection routine.

This implements the author's multistate prescription of 2026-12-20. It replaces
the earlier two-state proposal in the project handoff; in a larger manifold a
projection outcome need not be a pure state and is not itself a target energy.

## Focused validation

Built successfully with the existing `_build` Release configuration (Conda
Python 3.10, OpenMP and PCH enabled). Existing compiler warnings remain.
The four three-state checks in `unittests/check_revdish_acceptance.py` pass:
rejected event-step proposals restore the active pure state; accepted complement
projections retain two nonzero amplitudes; ordinary rejected proposals preserve
the propagated wavefunction; and no-switch elimination logs and recovers.
These are functional checks, not production-rate validation.

Commands from the Libra root:

```sh
/home/alexvakimov/SOFTWARE/Conda/envs/libra/bin/cmake --build _build --target libra_core -j 4
PYTHONPATH=_build/src:src /home/alexvakimov/SOFTWARE/Conda/envs/libra/bin/python -W ignore unittests/check_revdish_acceptance.py
```

Tested extension: `/home/alexvakimov/SOFTWARE/libra/_build/src/liblibra_core.so`.
SHA256: `6ddef60b1b728a89b130436049e9aed5f200f3511ee63239c1a731dea04abb7e`.
Build and check logs are saved in the analysis workspace under
`dish_regression_results/multistate_acceptance_v1/`.
No system installation or production runs were performed.

The checks also support pytest without executing dynamics during collection:
`PYTHONPATH=_build/src:src python -m pytest -q unittests/check_revdish_acceptance.py`.

After the deprecated-flag fix, rebuilding succeeded and pytest reports four
passed checks. The test inputs omit the deprecated flag.
