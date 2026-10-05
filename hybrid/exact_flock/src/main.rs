mod exact;

fn main() {
    if let Err(error) = exact::serve() {
        eprintln!("{error}");
        std::process::exit(1);
    }
}
