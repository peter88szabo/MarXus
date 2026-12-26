//! Display-label sanitization for the project's literal-comma CSV output.
//!
//! These writers deliberately do not implement CSV quoting. Dynamic display labels therefore use
//! semicolons in place of commas so they cannot create additional fields.

/// Return a dynamic CSV display label with literal commas replaced by semicolons.
///
/// Comma-free labels retain their original bytes; no quoting or other escaping is applied.
pub fn csv_label(text: &str) -> String {
    text.replace(',', ";")
}

#[cfg(test)]
mod tests {
    use super::csv_label;

    #[test]
    fn replaces_only_literal_commas() {
        assert_eq!(csv_label("well,channel,alternate"), "well;channel;alternate");
        assert_eq!(csv_label("plain-label_123"), "plain-label_123");
        assert_eq!(csv_label("semicolon;and \"quotes\""), "semicolon;and \"quotes\"");
        assert_eq!(csv_label(""), "");
    }
}
