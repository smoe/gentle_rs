//! Shared, append-only journal versions for snapshots and undo checkpoints.

use super::OperationRecord;
use serde::de::{SeqAccess, Visitor};
use serde::ser::SerializeSeq;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::fmt;
use std::sync::{Arc, OnceLock};

const CHUNK_RECORDS: usize = 64;

#[derive(Clone)]
struct JournalChunk {
    previous: Option<Arc<JournalChunk>>,
    records: Vec<Arc<OperationRecord>>,
}

impl Drop for JournalChunk {
    fn drop(&mut self) {
        // Release an exclusively owned prefix iteratively, even for long sessions.
        let mut previous = self.previous.take();
        while let Some(mut chunk) = previous.and_then(Arc::into_inner) {
            previous = chunk.previous.take();
        }
    }
}

#[derive(Default)]
pub(super) struct OperationJournal {
    tail: Option<Arc<JournalChunk>>,
    len: usize,
    contiguous: OnceLock<Arc<[OperationRecord]>>,
}

impl Clone for OperationJournal {
    fn clone(&self) -> Self {
        Self {
            tail: self.tail.clone(),
            len: self.len,
            contiguous: self
                .contiguous
                .get()
                .cloned()
                .map_or_else(OnceLock::new, OnceLock::from),
        }
    }
}

impl OperationJournal {
    pub(super) fn len(&self) -> usize {
        self.len
    }

    #[cfg(test)]
    pub(super) fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub(super) fn push(&mut self, record: OperationRecord) {
        let record = Arc::new(record);
        if let Some(tail) = self
            .tail
            .as_mut()
            .filter(|chunk| chunk.records.len() < CHUNK_RECORDS)
        {
            // Fork at most one chunk of handles, never clone a record payload.
            Arc::make_mut(tail).records.push(record);
        } else {
            let mut records = Vec::with_capacity(CHUNK_RECORDS);
            records.push(record);
            self.tail = Some(Arc::new(JournalChunk {
                previous: self.tail.take(),
                records,
            }));
        }
        self.len += 1;
        self.contiguous = OnceLock::new();
    }

    pub(super) fn last(&self) -> Option<&OperationRecord> {
        self.tail.as_ref()?.records.last().map(Arc::as_ref)
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &OperationRecord> {
        self.iter_from(0)
    }

    pub(super) fn iter_from(&self, start: usize) -> impl Iterator<Item = &OperationRecord> {
        let mut remaining = self.len.saturating_sub(start);
        let mut chunk = self.tail.as_deref();
        let mut ranges = Vec::new();
        while remaining != 0 {
            let current = chunk.expect("journal length matches its chunks");
            let count = current.records.len().min(remaining);
            ranges.push(&current.records[current.records.len() - count..]);
            remaining -= count;
            chunk = current.previous.as_deref();
        }
        ranges.into_iter().rev().flatten().map(Arc::as_ref)
    }

    pub(super) fn iter_rev(&self) -> impl Iterator<Item = &OperationRecord> {
        std::iter::successors(self.tail.as_deref(), |&chunk| chunk.previous.as_deref())
            .flat_map(|chunk| chunk.records.iter().rev())
            .map(Arc::as_ref)
    }

    /// Materialize only for callers of the legacy public slice API.
    pub(super) fn as_slice(&self) -> &[OperationRecord] {
        self.contiguous
            .get_or_init(|| self.iter().cloned().collect())
            .as_ref()
    }
}

impl fmt::Debug for OperationJournal {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.debug_list().entries(self.iter()).finish()
    }
}

impl Serialize for OperationJournal {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let mut sequence = serializer.serialize_seq(Some(self.len))?;
        for record in self.iter() {
            sequence.serialize_element(record)?;
        }
        sequence.end()
    }
}

impl<'de> Deserialize<'de> for OperationJournal {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct JournalVisitor;

        impl<'de> Visitor<'de> for JournalVisitor {
            type Value = OperationJournal;

            fn expecting(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
                formatter.write_str("a sequence of operation records")
            }

            fn visit_seq<S: SeqAccess<'de>>(
                self,
                mut sequence: S,
            ) -> Result<Self::Value, S::Error> {
                let mut journal = OperationJournal::default();
                while let Some(record) = sequence.next_element()? {
                    journal.push(record);
                }
                Ok(journal)
            }
        }

        deserializer.deserialize_seq(JournalVisitor)
    }
}

#[cfg(test)]
#[path = "operation_journal_tests.rs"]
mod tests;
