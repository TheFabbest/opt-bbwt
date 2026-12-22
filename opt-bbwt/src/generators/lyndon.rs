//! Lazy generation of Lyndon words.

/// An iterator over Lyndon words of one exact length.
///
/// Words are produced in lexicographic order over the selected byte alphabet.
/// The iterator uses Duval's necklace-generation recurrence and yields only
/// primitive words (those whose least period is their full length).
pub struct LyndonWords {
    alphabet_size: usize,
    base_byte: u8,
    length: usize,
    stack: Vec<Frame>,
}

struct Frame {
    word: Vec<usize>,
    period: usize,
    next_child: usize,
}

impl LyndonWords {
    /// Creates an iterator over words using `alphabet_size` consecutive bytes
    /// starting at `base_byte`.
    ///
    /// If the alphabet would extend past `u8::MAX`, the iterator is empty.
    pub fn new(length: usize, alphabet_size: usize, base_byte: u8) -> Self {
        if length == 0 || alphabet_size == 0 {
            return Self {
                alphabet_size: 0,
                base_byte,
                length,
                stack: Vec::new(),
            };
        }

        let Ok(last_offset) = u8::try_from(alphabet_size - 1) else {
            return Self {
                alphabet_size: 0,
                base_byte,
                length,
                stack: Vec::new(),
            };
        };
        if base_byte.checked_add(last_offset).is_none() {
            return Self {
                alphabet_size: 0,
                base_byte,
                length,
                stack: Vec::new(),
            };
        }

        let stack = (0..alphabet_size)
            .rev()
            .map(|symbol| Frame {
                word: vec![symbol],
                period: 1,
                next_child: 0,
            })
            .collect();

        Self {
            alphabet_size,
            base_byte,
            length,
            stack,
        }
    }
}

impl Iterator for LyndonWords {
    type Item = Vec<u8>;

    fn next(&mut self) -> Option<Self::Item> {
        while let Some(frame) = self.stack.last_mut() {
            let word_length = frame.word.len();
            if word_length == self.length {
                if frame.period == self.length {
                    let word = frame
                        .word
                        .iter()
                        .map(|&symbol| self.base_byte + symbol as u8)
                        .collect();
                    self.stack.pop();
                    return Some(word);
                }

                self.stack.pop();
                continue;
            }

            let first_child = frame.word[word_length - frame.period];
            if frame.next_child == 0 {
                frame.next_child = 1;
                let mut word = frame.word.clone();
                word.push(first_child);
                let period = frame.period;
                self.stack.push(Frame {
                    word,
                    period,
                    next_child: 0,
                });
            } else {
                let symbol = first_child + frame.next_child;
                if symbol >= self.alphabet_size {
                    self.stack.pop();
                    continue;
                }

                frame.next_child += 1;
                let mut word = frame.word.clone();
                word.push(symbol);
                self.stack.push(Frame {
                    word,
                    period: word_length + 1,
                    next_child: 0,
                });
            }
        }

        None
    }
}

/// Returns a lazy iterator over Lyndon words of `exact_length` over an alphabet
/// starting at `b'a'`.
///
/// A zero length or alphabet size produces an empty iterator.
pub fn lyndon_words(exact_length: usize, alphabet_size: usize) -> LyndonWords {
    LyndonWords::new(exact_length, alphabet_size, b'a')
}

/// Returns a lazy iterator over Lyndon words of `exact_length` over an alphabet
/// starting at `base_byte`.
///
/// The alphabet consists of `alphabet_size` consecutive byte values. If it
/// would extend past `u8::MAX`, the iterator is empty.
pub fn lyndon_words_with_base(
    exact_length: usize,
    alphabet_size: usize,
    base_byte: u8,
) -> LyndonWords {
    LyndonWords::new(exact_length, alphabet_size, base_byte)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generates_exact_length_binary_lyndon_words() {
        assert_eq!(
            lyndon_words(3, 2).collect::<Vec<_>>(),
            [b"aab".to_vec(), b"abb".to_vec()]
        );
        assert_eq!(
            lyndon_words(4, 2).collect::<Vec<_>>(),
            [b"aaab".to_vec(), b"aabb".to_vec(), b"abbb".to_vec()]
        );
        assert_eq!(
            lyndon_words(3, 3).collect::<Vec<_>>(),
            [
                b"aab".to_vec(),
                b"aac".to_vec(),
                b"abb".to_vec(),
                b"abc".to_vec(),
                b"acb".to_vec(),
                b"acc".to_vec(),
                b"bbc".to_vec(),
                b"bcc".to_vec()
            ]
        );
    }

    #[test]
    fn generates_each_single_symbol_as_a_length_one_word() {
        assert_eq!(
            lyndon_words(1, 3).collect::<Vec<_>>(),
            [b"a".to_vec(), b"b".to_vec(), b"c".to_vec()]
        );
    }

    #[test]
    fn supports_a_custom_base_byte() {
        assert_eq!(
            lyndon_words_with_base(2, 2, b'x').collect::<Vec<_>>(),
            [b"xy".to_vec()]
        );
    }

    #[test]
    fn supports_the_last_byte_as_a_single_symbol() {
        assert_eq!(
            lyndon_words_with_base(1, 1, u8::MAX).collect::<Vec<_>>(),
            [vec![u8::MAX]]
        );
    }

    #[test]
    fn empty_inputs_generate_no_words() {
        assert_eq!(lyndon_words(0, 3).count(), 0);
        assert!(lyndon_words(3, 0).next().is_none());
        assert!(lyndon_words_with_base(2, 2, u8::MAX).next().is_none());
        assert!(LyndonWords::new(1, usize::from(u8::MAX) + 2, 0)
            .next()
            .is_none());
    }
}
