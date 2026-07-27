# EBM_BFM preset

This preset enables estuarine (EBM) additions on top of the standard BFM standalone model.

## Build and deploy

From `BiogeochemicalFluxModel/`:

- Standard standalone (no EBM):

```bash
BFMDIR=$PWD ./build/bfm_configure.sh -gcd -p STANDALONE
```

- Standalone with EBM additions:

```bash
BFMDIR=$PWD ./build/bfm_configure.sh -gcd -p EBM_BFM
```

For compatibility with the original EBM_BFM workflow, the shorter command also
performs the full generate/compile/deploy sequence for this preset:

```bash
BFMDIR=$PWD ./build/bfm_configure.sh -g -p EBM_BFM
```

The EBM preset compiles in dedicated `EBM_BFM` mode with:

- `BFM_STANDALONE`
- `INCLUDE_PELCO2`

## Input data

The EBM preset expects `data_file = 'EBM_OUTPUT.txt'` in `Standalone.nml` generated from `namelists_bfm`.
Place `EBM_OUTPUT.txt` in the run directory before execution.
