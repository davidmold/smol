//! Native check: the applet's JSON for an input on stdin (same format as the page sends).
//! A first line "SCREEN" runs sm_screen's function on the rest instead.
use std::io::Read;
fn main() {
    let mut s = String::new();
    std::io::stdin().read_to_string(&mut s).unwrap();
    match s.strip_prefix("SCREEN\n") {
        Some(rest) => println!("{}", smol_applet::screen_text(rest)),
        None => println!("{}", smol_applet::run_text(&s)),
    }
}
