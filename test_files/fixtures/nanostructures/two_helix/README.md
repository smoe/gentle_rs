# Synthetic two-helix DNA nanostructure fixture

This fixture is synthetic and contains no patient or experimental data. It was generated with
`python3-scadnano` 0.21.1 (`.deb` SHA-256
`a917a00844d9fc960036fa5aa752a4b850c2805232dccfe6a5b824a1ee781d08`) by
`build_two_helix_fixture.py`.

The design contains two helices, one 64-nt scaffold, two 32-nt staples, crossovers, one insertion,
and one deletion. The scadnano file carries strand names and assigned sequences. The cadnano-v2
export intentionally demonstrates that those names and sequences are not retained, while topology
and indels remain comparable.

Regenerate in a clean environment with `python3-scadnano`, `python3-openpyxl`, and
`python3-tabulate` installed:

```sh
python3 build_two_helix_fixture.py . \
  --deb-sha256 a917a00844d9fc960036fa5aa752a4b850c2805232dccfe6a5b824a1ee781d08
sha256sum -c SHA256SUMS
```

GENtle uses both files to test format detection, byte provenance, topology normalization, explicit
loss reporting, and rejection of malformed links. It does not use this fixture as evidence that the
structure folds or is experimentally stable.
