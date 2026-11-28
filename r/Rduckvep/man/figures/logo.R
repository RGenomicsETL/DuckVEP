# Generate logo.svg, the DuckVEP hex sticker.
# Run: Rscript logo.R [OUT.svg]
#
# Three tracks, read downward. A transcript: exons joined by introns, with a
# variant marked on one exon. That exon opened into five codons, the changed
# base in red. The five amino acids those codons encode, the changed residue
# in red. The codons are HBB 5 to 9, counting the initial Met as 1, and the
# variant is the sickle-cell change p.Glu7Val, GAG to GTG.

args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "logo.svg"

night <- "#10142e"
yellow <- "#fff100"
water <- "#6fe0d8"
accent <- "#ff4b2b"
mono <- "'DejaVu Sans Mono', 'Menlo', 'Consolas', monospace"

codons <- c("ACT", "CCT", "GTG", "GAG", "AAG")
residues <- c("Thr", "Pro", "Val", "Glu", "Lys")
variant_codon <- 3L
variant_base <- 2L

# Transcript track.
track_y <- 142
exon <- function(x0, x1, h = 16, fill = yellow) {
  sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" rx="3" fill="%s"/>',
          x0, track_y - h / 2, x1 - x0, h, fill)
}
open_exon <- c(232, 288)
transcript <- c(
  sprintf('<rect x="92" y="%.1f" width="336" height="2" fill="%s"/>', track_y - 1, yellow),
  exon(92, 112, 8), exon(112, 150), exon(182, 208), exon(open_exon[[1L]], open_exon[[2L]]),
  exon(322, 376), exon(396, 414), exon(414, 428, 8),
  sprintf('<rect x="257.5" y="%.1f" width="5" height="26" rx="2.5" fill="%s"/>', track_y - 13, accent)
)

# Codon track: tiles of one base, three to a codon.
tile <- 22
tile_gap <- 3
codon_gap <- 12
codon_width <- 3 * tile + 2 * tile_gap
row_width <- length(codons) * codon_width + (length(codons) - 1L) * codon_gap
row_x <- 260 - row_width / 2
row_y <- 212
codon_x <- row_x + (seq_along(codons) - 1L) * (codon_width + codon_gap)
codon_mid <- codon_x + codon_width / 2

zoom <- sprintf(
  '<path d="M%.1f %.1f L%.1f %.1f M%.1f %.1f L%.1f %.1f" stroke="%s" stroke-width="1.4" stroke-dasharray="2 5" stroke-linecap="round" opacity="0.6" fill="none"/>',
  open_exon[[1L]], track_y + 10, row_x, row_y - 8,
  open_exon[[2L]], track_y + 10, row_x + row_width, row_y - 8, yellow)

tiles <- character()
for (i in seq_along(codons)) {
  for (j in 1:3) {
    changed <- i == variant_codon && j == variant_base
    x <- codon_x[[i]] + (j - 1L) * (tile + tile_gap)
    tiles <- c(
      tiles,
      sprintf('<rect x="%.1f" y="%.1f" width="%d" height="30" rx="4" fill="%s"/>',
              x, row_y, tile, if (changed) accent else yellow),
      sprintf('<text x="%.1f" y="%.1f" text-anchor="middle" font-family="%s" font-size="22" font-weight="700" fill="%s">%s</text>',
              x + tile / 2, row_y + 23, mono, if (changed) "#ffffff" else night,
              substr(codons[[i]], j, j))
    )
  }
}

# Amino-acid track: one bead under each codon, joined as a chain.
bead_y <- 318
links <- sprintf(
  '<path d="M%.1f %.1f V%.1f" stroke="%s" stroke-width="2" stroke-linecap="round" fill="none"/>',
  codon_mid, row_y + 36, bead_y - 34,
  ifelse(seq_along(codons) == variant_codon, accent, water))
chain <- sprintf('<rect x="%.1f" y="%.1f" width="%.1f" height="4" fill="%s"/>',
                 codon_mid[[1L]], bead_y - 2, codon_mid[[length(codons)]] - codon_mid[[1L]], water)
beads <- character()
for (i in seq_along(residues)) {
  changed <- i == variant_codon
  beads <- c(
    beads,
    sprintf('<circle cx="%.1f" cy="%d" r="30" fill="%s" stroke="%s" stroke-width="4"/>',
            codon_mid[[i]], bead_y, if (changed) accent else water, night),
    sprintf('<text x="%.1f" y="%d" text-anchor="middle" font-family="%s" font-size="21" font-weight="700" fill="%s">%s</text>',
            codon_mid[[i]], bead_y + 7, mono, if (changed) "#ffffff" else night, residues[[i]])
  )
}

hexagon <- "260,6 514,153 514,447 260,594 6,447 6,153"
svg <- c(
  '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 520 600" width="520" height="600" role="img" aria-labelledby="title">',
  '  <title id="title">duckvep</title>',
  '  <defs>',
  '    <radialGradient id="bg" cx="0.5" cy="0.42" r="0.75">',
  '      <stop offset="0" stop-color="#1f2759"/>',
  sprintf('      <stop offset="1" stop-color="%s"/>', night),
  '    </radialGradient>',
  '  </defs>',
  sprintf('  <polygon points="%s" fill="url(#bg)"/>', hexagon),
  '  <g transform="translate(260 262) scale(1.1) translate(-260 -238)">',
  paste0("    ", c(transcript, zoom, tiles, links, chain, beads)),
  "  </g>",
  sprintf('  <text x="260" y="478" text-anchor="middle" fill="%s" font-family="%s" font-size="56" font-weight="700">duck<tspan fill="#ffffff">vep</tspan></text>', yellow, mono),
  sprintf('  <polygon points="%s" fill="none" stroke="%s" stroke-width="12" stroke-linejoin="round"/>', hexagon, yellow),
  "</svg>"
)
writeLines(svg, out)
