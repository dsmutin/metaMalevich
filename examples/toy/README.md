# Toy example

Runs metamalevich on a three-node toy assembly graph and checks that neighbour mixing (`gated_neighbour`) beats the hard colouring on L1.

## Setup

```bash
conda env create -f ../../environment.yml
conda activate metamalevich
cd examples/toy
```

## Run

```bash
python run.py
```

Expected: exit code 0 and JSON:

```json
{
  "status": "ok",
  "ok": true,
  "input_path": null,
  "method": "gated_neighbour",
  "initial_l1": 0.6666666666666667,
  "resolved_l1": 0.12000000000000006,
  "beats_initial": true,
  "accuracy": 1.0
}
```
