//! Consequence vocabulary shared by reports, independent of coordinates and HGVS.

/// Effect of one changed codon with resolved reference and alternate residues.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CodingSubstitution {
    StartLost,
    StopRetained,
    Synonymous,
    StopGained,
    StopLost,
    Missense,
}

impl CodingSubstitution {
    /// Callers establish initiation from their own CDS evidence, not from
    /// the residue alone. Both residues use one-letter codes with '*' for stop.
    pub fn classify(reference: char, alternate: char, at_initiator: bool) -> Self {
        match (reference, alternate) {
            (a, b) if at_initiator && a != b => Self::StartLost,
            ('*', '*') => Self::StopRetained,
            (a, b) if a == b => Self::Synonymous,
            (_, '*') => Self::StopGained,
            ('*', _) => Self::StopLost,
            _ => Self::Missense,
        }
    }

    /// Sequence Ontology term for new annotations, not a protein HGVS assertion.
    pub fn term(self) -> &'static str {
        match self {
            Self::StartLost => "start_lost",
            Self::StopRetained => "stop_retained_variant",
            Self::Synonymous => "synonymous_variant",
            Self::StopGained => "stop_gained",
            Self::StopLost => "stop_lost",
            Self::Missense => "missense_variant",
        }
    }
}
