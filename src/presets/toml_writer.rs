//! A tiny builder for commented TOML text. Values are written by the
//! callers already formatted (strings with units, numbers, inline tables);
//! this only handles layout: tables, keys and comments.

use crate::units::SiValue;
use std::fmt::Display;

#[derive(Default)]
pub struct TomlDoc {
    text: String,
}

impl TomlDoc {
    /// A `# ...` comment line (one per line of `text`).
    pub fn comment(&mut self, text: &str) {
        for line in text.lines() {
            if line.is_empty() {
                self.text.push_str("#\n");
            } else {
                self.text.push_str("# ");
                self.text.push_str(line);
                self.text.push('\n');
            }
        }
    }

    /// A `[name]` table header, preceded by a blank line.
    pub fn table(&mut self, name: &str) {
        self.text.push_str(&format!("\n[{name}]\n"));
    }

    /// `key = value` with the value written verbatim.
    pub fn raw(&mut self, key: &str, value: impl Display) {
        self.text.push_str(&format!("{key} = {value}\n"));
    }

    /// `key = "value"`.
    pub fn string(&mut self, key: &str, value: &str) {
        self.raw(key, format!("\"{value}\""));
    }

    pub fn blank(&mut self) {
        self.text.push('\n');
    }

    pub fn finish(self) -> String {
        self.text
    }
}

/// Format a number with up to 4 significant digits, without noise.
pub fn number(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    let magnitude = v.abs().log10().floor() as i32;
    if (-3..5).contains(&magnitude) {
        let decimals = (3 - magnitude).max(0) as usize;
        let s = format!("{v:.decimals$}");
        if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').to_string() } else { s }
    } else {
        format!("{v:.3e}")
    }
}

/// `"<value> <unit>"` as a TOML string, for a number already in `unit`.
pub fn with_unit(value: f64, unit: &str) -> String {
    format!("\"{} {unit}\"", number(value))
}

/// A quantity as `"<SI value> <si_unit>"`; `si_unit` must be the SI unit of
/// `Q` (e.g. `"m"`, `"Pa"`, `"m^2/s"`).
pub fn quantity<Q: SiValue>(q: Q, si_unit: &str) -> String {
    with_unit(q.si(), si_unit)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_are_compact() {
        assert_eq!(number(1.0), "1");
        assert_eq!(number(0.0125), "0.0125");
        assert_eq!(number(1.5e-7), "1.500e-7");
        assert_eq!(number(123.456), "123.5");
    }
}
