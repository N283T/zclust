//! zclust — Pure-Zig linear-time protein & nucleotide sequence clustering engine
//! (Linclust / MMseqs2 + CD-HIT exact short-word filter mode).

pub const alphabet = @import("alphabet.zig");
pub const align_mod = @import("align.zig");
pub const linclust = @import("linclust.zig");
pub const cdhit = @import("cdhit.zig");

test {
    _ = alphabet;
    _ = align_mod;
    _ = linclust;
    _ = cdhit;
}
