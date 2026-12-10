//! Native check: the applet's JSON for an input on stdin (same format as the page sends).
use std::io::Read;
fn main() {
    let mut s = String::new();
    std::io::stdin().read_to_string(&mut s).unwrap();
    println!("{}", smol_applet::run_text(&s));
}
