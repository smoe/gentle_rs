# snapgene-reader

`snapgene-reader` reads and writes SnapGene `.dna` files through reusable Rust
data structures.

The crate is intentionally parser-first:

- no GENtle dependency
- preserves structured SnapGene packets that map cleanly onto stable records
- keeps unknown packet payloads available for downstream inspection
- exposes an optional `gb-io` adapter for projects that already use
  GenBank-like sequence models

## Current packet support

Parsed directly:

- `0x09` cookie
- `0x00` DNA
- `0x05` primers
- `0x06` notes
- `0x08` additional sequence properties
- `0x0A` features

Retained as raw packets in v1:

- any unrecognized packet type, including currently unparsed `0x03` and `0x0D`

## Example

```rust
use snapgene_reader::parse_path;

let parsed = parse_path("vector.dna")?;
println!("{}", parsed.dna.sequence.len());
println!("{:?}", parsed.dna.topology);
# Ok::<(), snapgene_reader::SnapGeneError>(())
```

With the optional `gb-io` feature:

```rust
use gb_io::seq::Seq;
use snapgene_reader::parse_path;

let parsed = parse_path("vector.dna")?;
let seq = Seq::try_from(&parsed)?;
println!("{}", seq.features.len());
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Status

For each primer record, the adapter applies the file's visibility thresholds
before projecting one `primer_bind` per distinct start, end and strand. If a
visible regular and simplified description coincide, the regular one wins;
a simplified-only site remains visible. Raw packet records are not modified,
and coincident sites belonging to different primer records remain separate.

`write_bytes(&parsed)` writes a new DNA snapshot. It uses a canonical packet
order for the typed DNA, feature, primer, note and additional-property records,
then writes retained opaque packets. This is not a byte-for-byte reconstruction
of a vendor document or support for its editor history. It checks nucleotide
content, bounded coordinates, XML text and packet length, and refuses opaque
packets with IDs reserved for typed records.

With `gb-io`, `SnapGeneFile::try_from(&seq)` projects simple local feature
ranges and joins on one strand. It refuses incompatible explicit molecule
types, even when the sequence contains only DNA letters. Inexact, remote and
unsupported compound locations are refused. `primer_bind` remains a feature,
not a reconstruction of a SnapGene primer record. As on import, text projected through the reader
may be normalized (for example, collapsed whitespace or stripped markup).

