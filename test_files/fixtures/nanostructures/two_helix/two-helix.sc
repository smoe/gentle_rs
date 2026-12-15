{
  "version": "0.21.1",
  "grid": "square",
  "helices": [
    {"grid_position": [0, 0]},
    {"grid_position": [0, 1]}
  ],
  "strands": [
    {
      "name": "scaffold",
      "color": "#0066cc",
      "sequence": "ACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGTTGCAAGTCACGT",
      "domains": [
        {"helix": 1, "forward": false, "start": 0, "end": 16, "insertions": [[6, 1]]},
        {"helix": 0, "forward": true, "start": 0, "end": 32, "deletions": [11]},
        {"helix": 1, "forward": false, "start": 16, "end": 32}
      ],
      "is_scaffold": true
    },
    {
      "name": "staple-left",
      "color": "#f74308",
      "sequence": "AACGTGACTTGCAACGTTGCAACGTGACTTGC",
      "domains": [
        {"helix": 1, "forward": true, "start": 0, "end": 16, "insertions": [[6, 1]]},
        {"helix": 0, "forward": false, "start": 0, "end": 16, "deletions": [11]}
      ]
    },
    {
      "name": "staple-right",
      "color": "#57bb00",
      "sequence": "GACTTGCAACGTGACTACGTGACTTGCAACGT",
      "domains": [
        {"helix": 0, "forward": false, "start": 16, "end": 32},
        {"helix": 1, "forward": true, "start": 16, "end": 32}
      ]
    }
  ]
}