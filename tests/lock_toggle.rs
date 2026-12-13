//! POINTERS digits (0 = fixed on the partner's strand, 1 = fixed on the own strand, 2 = toggleable;
//! Susan, 13 Dec 2026) and LOCK_TOGGLE (Simon's narrowing of Two to Tango, status notes 3.3 item
//! 2): another way of writing POINTERS with digits 1 (locked on string 1) and 2 (toggleable).

use smol::config::Config;

fn parse(extra: &str) -> Result<Config, String> {
    Config::parse(&format!("MUTATE 0.0002\n{extra}\n"))
}

#[test]
fn pointers_digits() {
    assert_eq!(parse("").unwrap().pointers, [2; 4], "default 2222");
    assert_eq!(parse("POINTERS 1021").unwrap().pointers, [1, 0, 2, 1]);
    assert_eq!(parse("POINTERS 2222").unwrap().pointers, [2; 4]);
    // the old scheme's 3 is refused with a message about the change
    let e = parse("POINTERS 3333").unwrap_err();
    assert!(e.contains("scheme changed"), "{e}");
    assert!(parse("POINTERS 1213").unwrap_err().contains("scheme changed"));
    for bad in ["222", "22222", "2a22", "-222"] {
        assert!(parse(&format!("POINTERS {bad}")).is_err(), "POINTERS {bad}");
    }
}

#[test]
fn lock_toggle_parses_to_pointers() {
    for (v, want) in [
        ("IRWF", [1, 1, 1, 1]),
        ("I", [1, 2, 2, 2]),
        ("R", [2, 1, 2, 2]),
        ("W", [2, 2, 1, 2]),
        ("F", [2, 2, 2, 1]),
        ("FW", [2, 2, 1, 1]),
        ("RI", [1, 1, 2, 2]),
        ("-", [2, 2, 2, 2]),
    ] {
        assert_eq!(parse(&format!("LOCK_TOGGLE {v}")).unwrap().pointers, want, "LOCK_TOGGLE {v}");
    }
    assert_eq!(parse("LOCK_TOGGLE IW").unwrap().pointers, parse("POINTERS 1212").unwrap().pointers);
    assert_eq!(parse("LOCK_TOGGLE").unwrap().pointers, [2; 4], "no letters: none locked");
    // the 16 subsets give the 16 conditions with digits in {1, 2}
    let mut seen = std::collections::HashSet::new();
    for m in 0..16u32 {
        let v: String = "IRWF".chars().enumerate().filter(|(k, _)| m >> k & 1 == 1).map(|(_, c)| c).collect();
        let p = parse(&format!("LOCK_TOGGLE {}", if v.is_empty() { "-".to_string() } else { v })).unwrap().pointers;
        assert!(p.iter().all(|&d| d == 1 || d == 2));
        seen.insert(p);
    }
    assert_eq!(seen.len(), 16);
    let c = parse("LOCK_TOGGLE W\nPOINTERS_WEND 1").unwrap();
    assert_eq!((c.pointers, c.pointers_wend), ([2, 2, 1, 2], true));
}

#[test]
fn lock_toggle_errors() {
    assert!(parse("LOCK_TOGGLE IRWF\nPOINTERS 1111").is_err(), "both given");
    assert!(parse("LOCK_TOGGLE IX").is_err(), "unknown letter");
    assert!(parse("LOCK_TOGGLE irwf").is_err(), "lower case");
    assert!(parse("LOCK_TOGGLE II").is_err(), "repeated letter");
    assert!(parse("LOCK_TOGGLE W\nSTRANDCOPY 1").is_err(), "rejected with STRANDCOPY, as POINTERS");
}
