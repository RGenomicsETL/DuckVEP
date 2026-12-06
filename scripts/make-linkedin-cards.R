#!/usr/bin/env Rscript
# Generate 4 crisp 16:9 LinkedIn / social visual cards for DuckVEP v2.0.0.
# Pure R + rsvg::rsvg_png() -> SVG + 2400x1350 retina PNGs in media/linkedin/.

out_dir <- "/root/duckvep/DuckVEP/media/linkedin"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Brand palette derived from r/Rduckvep/man/figures/logo.svg
NAVY <- "#151b3d"
YELLOW <- "#fff100"
CORAL <- "#ff4b2b"
BLUE <- "#3b82f6"
BLUE_LIGHT <- "#60a5fa"
SLATE_400 <- "#94a3b8"
SLATE_300 <- "#cbd5e1"
WHITE <- "#ffffff"

FONT_SANS <- "'Inter', 'DejaVu Sans', sans-serif"
FONT_DISP <- "'Inter Display', 'Inter', 'DejaVu Sans', sans-serif"
FONT_MONO <- "'DejaVu Sans Mono', 'Go Mono', monospace"

esc <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

MINI_HEX <- '
  <g transform="translate(1485, 34) scale(0.135)">
    <polygon points="260,6 514,153 514,447 260,594 6,447 6,153" fill="#1f2759" stroke="#fff100" stroke-width="14"/>
    <rect x="102" y="185" width="316" height="10" rx="5" fill="#fff100"/>
    <rect x="130" y="170" width="54" height="40" rx="8" fill="#fff100"/>
    <rect x="215" y="170" width="90" height="40" rx="8" fill="#fff100"/>
    <rect x="335" y="170" width="60" height="40" rx="8" fill="#fff100"/>
    <rect x="252" y="156" width="16" height="68" rx="8" fill="#ff4b2b"/>
    <text x="260" y="348" text-anchor="middle" font-family="\'DejaVu Sans Mono\', monospace" font-size="112" font-weight="800" fill="#ffffff">VEP</text>
    <text x="260" y="455" text-anchor="middle" font-family="\'Inter\', sans-serif" font-size="68" font-weight="700" fill="#fff100">2.0</text>
  </g>
'

svg_shell <- function(body, slide_num, kicker, title, subtitle) {
  paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1600 900" width="1600" height="900">\n',
    '  <defs>\n',
    '    <linearGradient id="bgGrad" x1="0" y1="0" x2="1" y2="1">\n',
    '      <stop offset="0%" stop-color="#0b0f24"/>\n',
    '      <stop offset="55%" stop-color="#141b3d"/>\n',
    '      <stop offset="100%" stop-color="#1b2352"/>\n',
    '    </linearGradient>\n',
    '    <linearGradient id="accentBar" x1="0" y1="0" x2="1" y2="0">\n',
    '      <stop offset="0%" stop-color="', YELLOW, '"/>\n',
    '      <stop offset="60%" stop-color="#fb923c"/>\n',
    '      <stop offset="100%" stop-color="', CORAL, '"/>\n',
    '    </linearGradient>\n',
    '    <linearGradient id="duckBar" x1="0" y1="0" x2="1" y2="0">\n',
    '      <stop offset="0%" stop-color="#ffe600"/>\n',
    '      <stop offset="100%" stop-color="#facc15"/>\n',
    '    </linearGradient>\n',
    '    <linearGradient id="blueBar" x1="0" y1="0" x2="1" y2="0">\n',
    '      <stop offset="0%" stop-color="#38bdf8"/>\n',
    '      <stop offset="100%" stop-color="#3b82f6"/>\n',
    '    </linearGradient>\n',
    '    <linearGradient id="emeraldBar" x1="0" y1="0" x2="1" y2="0">\n',
    '      <stop offset="0%" stop-color="#34d399"/>\n',
    '      <stop offset="100%" stop-color="#10b981"/>\n',
    '    </linearGradient>\n',
    '    <filter id="cardShadow" x="-4%" y="-4%" width="108%" height="112%">\n',
    '      <feDropShadow dx="0" dy="8" stdDeviation="12" flood-color="#000000" flood-opacity="0.35"/>\n',
    '    </filter>\n',
    '  </defs>\n',
    '  <rect width="1600" height="900" fill="url(#bgGrad)"/>\n',
    '  <rect x="0" y="0" width="1600" height="7" fill="url(#accentBar)"/>\n',
    '  <circle cx="1520" cy="840" r="240" fill="', BLUE, '" opacity="0.06"/>\n',
    '  <circle cx="120" cy="820" r="190" fill="', YELLOW, '" opacity="0.04"/>\n',
    '  <rect x="64" y="42" width="10" height="22" rx="3" fill="', YELLOW, '"/>\n',
    '  <text x="86" y="59" font-family="', FONT_SANS, '" font-size="17" font-weight="700" letter-spacing="2.2" fill="', YELLOW, '">', esc(kicker), '</text>\n',
    '  <text x="64" y="114" font-family="', FONT_DISP, '" font-size="44" font-weight="800" fill="', WHITE, '">', esc(title), '</text>\n',
    '  <text x="64" y="150" font-family="', FONT_SANS, '" font-size="21" font-weight="400" fill="', SLATE_300, '">', esc(subtitle), '</text>\n',
    MINI_HEX, '\n',
    body, '\n',
    '  <line x1="64" y1="842" x2="1536" y2="842" stroke="#2d3a6e" stroke-width="1.5"/>\n',
    '  <text x="64" y="874" font-family="', FONT_MONO, '" font-size="16" font-weight="600" fill="', SLATE_300, '">github.com/RGenomicsETL/DuckVEP</text>\n',
    '  <text x="480" y="874" font-family="', FONT_SANS, '" font-size="16" fill="', SLATE_400, '">Signed DuckDB 2.0 Extension  ·  Ensembl 116 Models on Hugging Face  ·  Browser Wasm Demo</text>\n',
    '  <text x="1536" y="874" text-anchor="end" font-family="', FONT_MONO, '" font-size="16" font-weight="700" fill="', YELLOW, '">', esc(slide_num), '</text>\n',
    '</svg>\n'
  )
}

make_card_1_speed <- function() {
  bars <- data.frame(
    label = c(
      "DuckVEP  compact count",
      "DuckVEP  rich count",
      "DuckVEP  compact Parquet",
      "vep-rs 1.1.0  TSV (--fork 4)",
      "DuckVEP  rich joined Parquet",
      "vep-rs 1.1.0  Parquet (--fork 4)"
    ),
    val = c(1.50, 3.50, 6.67, 11.28, 12.01, 22.39),
    val_str = c("1.50 s", "3.50 s", "6.67 s", "11.28 s", "12.01 s", "22.39 s"),
    fill = c("url(#duckBar)", "url(#duckBar)", "url(#emeraldBar)", "#64748b", "url(#blueBar)", "#475569"),
    text_col = c(YELLOW, YELLOW, "#34d399", SLATE_300, BLUE_LIGHT, SLATE_400),
    tag = c("15x vs vep-rs Parquet", "full CSQ + amino acids", "3.4x faster Parquet",
            "baseline TSV", "1.9x faster Parquet", "baseline Parquet"),
    stringsAsFactors = FALSE
  )

  y0 <- 286
  step <- 76
  max_w <- 640
  max_val <- 23.0
  bar_chunks <- vapply(seq_len(nrow(bars)), function(i) {
    y <- y0 + (i - 1) * step
    w <- max(18, (bars$val[i] / max_val) * max_w)
    is_duck <- startsWith(bars$label[i], "DuckVEP")
    lbl_col <- if (is_duck) WHITE else SLATE_300
    fw <- if (is_duck) 700 else 500
    sprintf(
      paste0(
        '  <text x="96" y="%d" font-family="%s" font-size="18" font-weight="%d" fill="%s">%s</text>\n',
        '  <text x="876" y="%d" text-anchor="end" font-family="%s" font-size="15.5" font-weight="600" fill="%s">%s</text>\n',
        '  <rect x="96" y="%d" width="%.0f" height="28" rx="6" fill="#0d132b"/>\n',
        '  <rect x="96" y="%d" width="%.1f" height="28" rx="6" fill="%s"/>\n',
        '  <text x="%.1f" y="%d" font-family="%s" font-size="18" font-weight="700" fill="%s">%s</text>\n'
      ),
      y, FONT_SANS, fw, lbl_col, esc(bars$label[i]),
      y, FONT_SANS, bars$text_col[i], esc(bars$tag[i]),
      y + 12, max_w,
      y + 12, w, bars$fill[i],
      96 + w + 14, y + 32, FONT_MONO, bars$text_col[i], esc(bars$val_str[i])
    )
  }, character(1))

  body <- paste0(
    '  <rect x="64" y="184" width="846" height="624" rx="18" fill="', NAVY, '" stroke="#2b3872" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="96" y="228" font-family="', FONT_DISP, '" font-size="24" font-weight="700" fill="', WHITE, '">4-Thread Head-to-Head (GRCh38 GIAB WGS)</text>\n',
    '  <text x="96" y="254" font-family="', FONT_SANS, '" font-size="15" fill="', SLATE_400, '">4.94M variants  -&gt;  47.28M transcript-consequence rows  ·  same 4 cores (CPUs 0-3)</text>\n',
    paste(bar_chunks, collapse = ""),
    '  <text x="96" y="782" font-family="', FONT_MONO, '" font-size="13.5" fill="', SLATE_400, '">SET preserve_insertion_order = false;  COPY (...) TO \'out\' (FORMAT parquet, PER_THREAD_OUTPUT);</text>\n',
    '  <rect x="938" y="184" width="286" height="162" rx="18" fill="', NAVY, '" stroke="', YELLOW, '" stroke-width="1.8" filter="url(#cardShadow)"/>\n',
    '  <text x="964" y="222" font-family="', FONT_SANS, '" font-size="15" font-weight="700" letter-spacing="1" fill="', YELLOW, '">PARQUET EXPORT</text>\n',
    '  <text x="964" y="286" font-family="', FONT_DISP, '" font-size="56" font-weight="800" fill="', WHITE, '">3.4x</text>\n',
    '  <text x="964" y="322" font-family="', FONT_SANS, '" font-size="16" fill="', SLATE_300, '">faster than vep-rs 1.1.0</text>\n',
    '  <rect x="1250" y="184" width="286" height="162" rx="18" fill="', NAVY, '" stroke="#34d399" stroke-width="1.8" filter="url(#cardShadow)"/>\n',
    '  <text x="1276" y="222" font-family="', FONT_SANS, '" font-size="15" font-weight="700" letter-spacing="1" fill="#34d399">PEAK RSS (1 CORE)</text>\n',
    '  <text x="1276" y="286" font-family="', FONT_DISP, '" font-size="56" font-weight="800" fill="', WHITE, '">0.27</text>\n',
    '  <text x="1410" y="286" font-family="', FONT_DISP, '" font-size="24" font-weight="700" fill="#34d399">GiB</text>\n',
    '  <text x="1276" y="322" font-family="', FONT_SANS, '" font-size="16" fill="', SLATE_300, '">3x lower RAM than vep-rs</text>\n',
    '  <rect x="938" y="372" width="598" height="436" rx="18" fill="', NAVY, '" stroke="#2b3872" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="970" y="418" font-family="', FONT_DISP, '" font-size="24" font-weight="700" fill="', WHITE, '">Laptop-Scale Memory (Per-Contig Mode)</text>\n',
    '  <text x="970" y="445" font-family="', FONT_SANS, '" font-size="15" fill="', SLATE_400, '">Single core · memory_limit = \'512MB\' · incl. read_bcf(BCF)</text>\n',
    '  <text x="970" y="494" font-family="', FONT_SANS, '" font-size="17" font-weight="700" fill="', WHITE, '">DuckVEP  compact count</text>\n',
    '  <text x="1504" y="494" text-anchor="end" font-family="', FONT_MONO, '" font-size="16" font-weight="700" fill="#34d399">0.27 GiB  ·  12.67 s</text>\n',
    '  <rect x="970" y="506" width="534" height="24" rx="6" fill="#0d132b"/>\n',
    '  <rect x="970" y="506" width="176" height="24" rx="6" fill="url(#emeraldBar)"/>\n',
    '  <text x="970" y="566" font-family="', FONT_SANS, '" font-size="17" font-weight="700" fill="', WHITE, '">DuckVEP  compact Parquet</text>\n',
    '  <text x="1504" y="566" text-anchor="end" font-family="', FONT_MONO, '" font-size="16" font-weight="700" fill="', YELLOW, '">0.35 GiB  ·  24.59 s</text>\n',
    '  <rect x="970" y="578" width="534" height="24" rx="6" fill="#0d132b"/>\n',
    '  <rect x="970" y="578" width="228" height="24" rx="6" fill="url(#duckBar)"/>\n',
    '  <text x="970" y="638" font-family="', FONT_SANS, '" font-size="17" font-weight="700" fill="', WHITE, '">DuckVEP  rich Parquet</text>\n',
    '  <text x="1504" y="638" text-anchor="end" font-family="', FONT_MONO, '" font-size="16" font-weight="700" fill="', BLUE_LIGHT, '">0.43 GiB  ·  36.98 s</text>\n',
    '  <rect x="970" y="650" width="534" height="24" rx="6" fill="#0d132b"/>\n',
    '  <rect x="970" y="650" width="280" height="24" rx="6" fill="url(#blueBar)"/>\n',
    '  <text x="970" y="710" font-family="', FONT_SANS, '" font-size="17" font-weight="500" fill="', SLATE_300, '">vep-rs 1.1.0  TSV (1 core)</text>\n',
    '  <text x="1504" y="710" text-anchor="end" font-family="', FONT_MONO, '" font-size="16" font-weight="600" fill="', SLATE_400, '">0.82 GiB  ·  23.20 s</text>\n',
    '  <rect x="970" y="722" width="534" height="24" rx="6" fill="#0d132b"/>\n',
    '  <rect x="970" y="722" width="534" height="24" rx="6" fill="#64748b"/>\n',
    '  <text x="970" y="782" font-family="', FONT_SANS, '" font-size="14.5" fill="', SLATE_400, '">Both engines compute all 47.28M rows. Full benchmark script &amp; CSVs in repo.</text>\n'
  )

  svg_shell(
    body, "01 / 04",
    "DUCKVEP 2.0  ·  SPEED & MEMORY",
    "47.3M Transcript Calls in 1.5s, or 0.27 GiB RAM",
    "Full whole-genome GRCh38 annotation in plain SQL, benchmarked head-to-head against vep-rs 1.1.0"
  )
}

make_card_2_composition <- function() {
  body <- paste0(
    '  <rect x="64" y="190" width="400" height="535" rx="18" fill="', NAVY, '" stroke="#2b3872" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="94" y="232" font-family="', FONT_SANS, '" font-size="15" font-weight="700" letter-spacing="1.5" fill="', BLUE_LIGHT, '">1. DIRECT FILE &amp; CLOUD READS</text>\n',
    '  <rect x="94" y="256" width="340" height="86" rx="12" fill="#0d132b" stroke="#263569" stroke-width="1.2"/>\n',
    '  <text x="114" y="288" font-family="', FONT_SANS, '" font-size="19" font-weight="700" fill="', WHITE, '">VCF / BCF &amp; bigWig / tabix</text>\n',
    '  <text x="114" y="316" font-family="', FONT_MONO, '" font-size="14" fill="', BLUE_LIGHT, '">DuckHTS: read_bcf · read_bigwig</text>\n',
    '  <rect x="94" y="358" width="340" height="86" rx="12" fill="#0d132b" stroke="#263569" stroke-width="1.2"/>\n',
    '  <text x="114" y="390" font-family="', FONT_SANS, '" font-size="19" font-weight="700" fill="', WHITE, '">Ensembl 116 / RefSeq / Merged</text>\n',
    '  <text x="114" y="418" font-family="', FONT_MONO, '" font-size="14" fill="', YELLOW, '">Prebuilt .duckdb on Hugging Face</text>\n',
    '  <rect x="94" y="460" width="340" height="86" rx="12" fill="#0d132b" stroke="#263569" stroke-width="1.2"/>\n',
    '  <text x="114" y="492" font-family="', FONT_SANS, '" font-size="19" font-weight="700" fill="', WHITE, '">ClinVar · gnomAD · CADD · BED</text>\n',
    '  <text x="114" y="520" font-family="', FONT_MONO, '" font-size="14" fill="#34d399">Parquet / S3 / HTTPS / DuckDB VFS</text>\n',
    '  <rect x="94" y="562" width="340" height="136" rx="12" fill="#171f47" stroke="', YELLOW, '" stroke-width="1.2" stroke-dasharray="6 4"/>\n',
    '  <text x="114" y="596" font-family="', FONT_SANS, '" font-size="17" font-weight="700" fill="', YELLOW, '">No custom plugin ABI needed</text>\n',
    '  <text x="114" y="624" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_300, '">Every conservation track, allele</text>\n',
    '  <text x="114" y="648" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_300, '">frequency table, or external API</text>\n',
    '  <text x="114" y="672" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_300, '">is just another SQL table.</text>\n',
    '  <path d="M472 456 L518 456" stroke="', YELLOW, '" stroke-width="4" stroke-linecap="round"/>\n',
    '  <polygon points="516,445 536,456 516,467" fill="', YELLOW, '"/>\n',
    '  <rect x="542" y="190" width="516" height="535" rx="18" fill="#18204a" stroke="', YELLOW, '" stroke-width="2.2" filter="url(#cardShadow)"/>\n',
    '  <text x="572" y="232" font-family="', FONT_SANS, '" font-size="15" font-weight="700" letter-spacing="1.5" fill="', YELLOW, '">2. ONE SQL ENGINE (DUCKDB + DUCKVEP)</text>\n',
    '  <rect x="572" y="256" width="456" height="82" rx="12" fill="#0d132b" stroke="', YELLOW, '" stroke-width="1.2"/>\n',
    '  <text x="594" y="287" font-family="', FONT_MONO, '" font-size="18" font-weight="700" fill="', YELLOW, '">duckvep_annotate_sql(...)</text>\n',
    '  <text x="594" y="316" font-family="', FONT_SANS, '" font-size="14.2" fill="', SLATE_300, '">SO consequences · HGVSc/HGVSp · NMD · Regulatory · SVs</text>\n',
    '  <rect x="572" y="352" width="220" height="86" rx="12" fill="#0d132b" stroke="#2d3c7a" stroke-width="1.2"/>\n',
    '  <text x="592" y="384" font-family="', FONT_MONO, '" font-size="16" font-weight="700" fill="#34d399">duckvep_lof_sql</text>\n',
    '  <text x="592" y="410" font-family="', FONT_SANS, '" font-size="14.5" fill="', SLATE_300, '">Native LOFTEE rules</text>\n',
    '  <rect x="808" y="352" width="220" height="86" rx="12" fill="#0d132b" stroke="#2d3c7a" stroke-width="1.2"/>\n',
    '  <text x="828" y="384" font-family="', FONT_MONO, '" font-size="16" font-weight="700" fill="', BLUE_LIGHT, '">duckvep_haplotypes</text>\n',
    '  <text x="828" y="410" font-family="', FONT_SANS, '" font-size="14.5" fill="', SLATE_300, '">Phased multi-variant</text>\n',
    '  <rect x="572" y="452" width="456" height="106" rx="12" fill="#0d132b" stroke="#34d399" stroke-width="1.4"/>\n',
    '  <text x="594" y="484" font-family="', FONT_SANS, '" font-size="18" font-weight="700" fill="', WHITE, '">Relational Joins at Columnar Speed</text>\n',
    '  <text x="594" y="512" font-family="', FONT_SANS, '" font-size="15.5" fill="#34d399">· VariantKey / exact hash joins (ClinVar, gnomAD)</text>\n',
    '  <text x="594" y="538" font-family="', FONT_SANS, '" font-size="15.5" fill="#34d399">· RegionKey IEJoin: 109x faster interval overlaps</text>\n',
    '  <rect x="572" y="572" width="456" height="126" rx="12" fill="#0d132b" stroke="#fb923c" stroke-width="1.4"/>\n',
    '  <text x="594" y="604" font-family="', FONT_SANS, '" font-size="18" font-weight="700" fill="', WHITE, '">Live API Fan-Out Inside SQL</text>\n',
    '  <text x="594" y="632" font-family="', FONT_MONO, '" font-size="14.5" fill="#fb923c">ducknng: parallel HTTP calls per variant/gene</text>\n',
    '  <text x="594" y="660" font-family="', FONT_SANS, '" font-size="15" fill="', SLATE_300, '">Enrich filtered HIGH-impact hits from Ensembl REST,</text>\n',
    '  <text x="594" y="682" font-family="', FONT_SANS, '" font-size="15" fill="', SLATE_300, '">MyVariant.info, or internal APIs without leaving SQL.</text>\n',
    '  <path d="M1066 456 L1112 456" stroke="', YELLOW, '" stroke-width="4" stroke-linecap="round"/>\n',
    '  <polygon points="1110,445 1130,456 1110,467" fill="', YELLOW, '"/>\n',
    '  <rect x="1136" y="190" width="400" height="535" rx="18" fill="', NAVY, '" stroke="#2b3872" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="1166" y="232" font-family="', FONT_SANS, '" font-size="15" font-weight="700" letter-spacing="1.5" fill="#34d399">3. ZERO-GLUE OUTPUTS</text>\n',
    '  <rect x="1166" y="256" width="340" height="92" rx="12" fill="#0d132b" stroke="#34d399" stroke-width="1.4"/>\n',
    '  <text x="1186" y="289" font-family="', FONT_SANS, '" font-size="19" font-weight="700" fill="', WHITE, '">Native BGZF VCF Export</text>\n',
    '  <text x="1186" y="317" font-family="', FONT_MONO, '" font-size="14" fill="#34d399">COPY (...) TO \'out.vcf.gz\'</text>\n',
    '  <text x="1186" y="337" font-family="', FONT_MONO, '" font-size="14" fill="', SLATE_400, '">(FORMAT csq, HEADER_VCF ...)</text>\n',
    '  <rect x="1166" y="366" width="340" height="82" rx="12" fill="#0d132b" stroke="#263569" stroke-width="1.2"/>\n',
    '  <text x="1186" y="398" font-family="', FONT_SANS, '" font-size="19" font-weight="700" fill="', WHITE, '">Parquet / DuckLake / Iceberg</text>\n',
    '  <text x="1186" y="426" font-family="', FONT_MONO, '" font-size="14" fill="', YELLOW, '">6.67 s for 47.3M rows (4 threads)</text>\n',
    '  <rect x="1166" y="466" width="340" height="82" rx="12" fill="#0d132b" stroke="#263569" stroke-width="1.2"/>\n',
    '  <text x="1186" y="498" font-family="', FONT_SANS, '" font-size="19" font-weight="700" fill="', WHITE, '">R (Rduckvep) · Python · CLI</text>\n',
    '  <text x="1186" y="526" font-family="', FONT_SANS, '" font-size="14.5" fill="', SLATE_300, '">Signed repo, zero -unsigned flags</text>\n',
    '  <rect x="1166" y="566" width="340" height="132" rx="12" fill="#0d132b" stroke="', BLUE, '" stroke-width="1.4"/>\n',
    '  <text x="1186" y="599" font-family="', FONT_SANS, '" font-size="19" font-weight="700" fill="', WHITE, '">Browser-Native (Wasm)</text>\n',
    '  <text x="1186" y="627" font-family="', FONT_SANS, '" font-size="15" fill="', BLUE_LIGHT, '">Runs in Chrome/Firefox via</text>\n',
    '  <text x="1186" y="651" font-family="', FONT_SANS, '" font-size="15" fill="', BLUE_LIGHT, '">DuckDB-Wasm 2.0 with zero</text>\n',
    '  <text x="1186" y="675" font-family="', FONT_SANS, '" font-size="15" fill="', BLUE_LIGHT, '">backend server.</text>\n',
    '  <rect x="64" y="748" width="1472" height="72" rx="14" fill="#0d132b" stroke="#2d3c7a" stroke-width="1.5"/>\n',
    '  <text x="800" y="791" text-anchor="middle" font-family="', FONT_DISP, '" font-size="22" font-weight="700" fill="', WHITE, '">Stop writing Perl/Python glue between annotators.  <tspan fill="', YELLOW, '">Compose genomics in SQL.</tspan></text>\n'
  )

  svg_shell(
    body, "02 / 04",
    "DUCKVEP 2.0  ·  THE SQL COMPOSITION THESIS",
    "One SQL Engine. Zero Glue Scripts.",
    "Annotate, filter, join conservation/ClinVar, call APIs, and write BGZF VCF or Parquet in one query"
  )
}

make_card_3_capabilities <- function() {
  rows <- data.frame(
    feat = c(
      "Core CSQ, HGVS, NMD, SVs & Regulatory",
      "Phased Multi-Variant Haplotypes",
      "Plugin / Annotation Ecosystem",
      "Columnar Parquet & Relational Joins",
      "Native BGZF VCF Export",
      "R / Python / CLI / Browser Wasm",
      "Differential Proof vs Ensembl VEP 116.3"
    ),
    dv = c(
      "Full (Ensembl 116.3)",
      "Native SQL table fn",
      "SQL + DuckHTS + ducknng",
      "Native DuckDB engine",
      "COPY ... (FORMAT csq)",
      "All 4 (signed repo)",
      "11 campaigns · 0 diff"
    ),
    vep = c("Reference oracle", "Haplosaurus plugin", "Perl plugins",
            "TSV / JSON / VCF", "Native VCF", "Perl CLI only", "Self"),
    vrs = c("Full (incl. SVs)", "Not built-in", "31+ Rust + C-ABI",
            "Parquet + TSV/VCF", "Native VCF", "CLI + Rust crate", "Not published"),
    stringsAsFactors = FALSE
  )

  y0 <- 266
  rh <- 62
  row_chunks <- vapply(seq_len(nrow(rows)), function(i) {
    y <- y0 + (i - 1) * rh
    bg <- if (i %% 2 == 1) "#111736" else "#161e45"
    sprintf(
      paste0(
        '  <rect x="64" y="%d" width="1472" height="%d" fill="%s"/>\n',
        '  <line x1="64" y1="%d" x2="1536" y2="%d" stroke="#253166" stroke-width="1"/>\n',
        '  <text x="90" y="%d" font-family="%s" font-size="18.5" font-weight="600" fill="%s">%s</text>\n',
        '  <rect x="592" y="%d" width="290" height="36" rx="8" fill="#0b2e27" stroke="#10b981" stroke-width="1"/>\n',
        '  <text x="737" y="%d" text-anchor="middle" font-family="%s" font-size="16.5" font-weight="700" fill="#6ee7b7">%s</text>\n',
        '  <text x="1055" y="%d" text-anchor="middle" font-family="%s" font-size="16.5" fill="%s">%s</text>\n',
        '  <text x="1370" y="%d" text-anchor="middle" font-family="%s" font-size="16.5" fill="%s">%s</text>\n'
      ),
      y, rh, bg,
      y + rh, y + rh,
      y + 38, FONT_SANS, WHITE, esc(rows$feat[i]),
      y + 13,
      y + 37, FONT_SANS, esc(rows$dv[i]),
      y + 38, FONT_SANS, SLATE_300, esc(rows$vep[i]),
      y + 38, FONT_SANS, SLATE_300, esc(rows$vrs[i])
    )
  }, character(1))

  body <- paste0(
    '  <rect x="64" y="186" width="1472" height="514" rx="18" fill="', NAVY, '" stroke="#2b3872" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <rect x="64" y="186" width="1472" height="78" rx="18" fill="#1e2759"/>\n',
    '  <rect x="64" y="236" width="1472" height="28" fill="#1e2759"/>\n',
    '  <text x="90" y="234" font-family="', FONT_SANS, '" font-size="16" font-weight="700" letter-spacing="1.2" fill="', SLATE_300, '">CAPABILITY</text>\n',
    '  <text x="737" y="234" text-anchor="middle" font-family="', FONT_DISP, '" font-size="21" font-weight="800" fill="', YELLOW, '">DuckVEP 2.0</text>\n',
    '  <text x="1055" y="234" text-anchor="middle" font-family="', FONT_DISP, '" font-size="20" font-weight="700" fill="', SLATE_300, '">Ensembl VEP 116.3</text>\n',
    '  <text x="1370" y="234" text-anchor="middle" font-family="', FONT_DISP, '" font-size="20" font-weight="700" fill="', SLATE_300, '">vep-rs 1.1.0</text>\n',
    paste(row_chunks, collapse = ""),
    '  <rect x="64" y="722" width="350" height="96" rx="14" fill="', NAVY, '" stroke="#10b981" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="90" y="762" font-family="', FONT_DISP, '" font-size="34" font-weight="800" fill="#34d399">2.27M+</text>\n',
    '  <text x="90" y="796" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_300, '">variants matched · 0 discordant</text>\n',
    '  <rect x="438" y="722" width="350" height="96" rx="14" fill="', NAVY, '" stroke="', YELLOW, '" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="464" y="762" font-family="', FONT_DISP, '" font-size="34" font-weight="800" fill="', YELLOW, '">1,510 / 1,510</text>\n',
    '  <text x="464" y="796" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_300, '">ASan OOM fault injections passed</text>\n',
    '  <rect x="812" y="722" width="350" height="96" rx="14" fill="', NAVY, '" stroke="', BLUE, '" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="838" y="762" font-family="', FONT_DISP, '" font-size="34" font-weight="800" fill="', BLUE_LIGHT, '">1,000 / 1,000</text>\n',
    '  <text x="838" y="796" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_300, '">Mutalyzer + VEP HGVS fuzz checks</text>\n',
    '  <rect x="1186" y="722" width="350" height="96" rx="14" fill="', NAVY, '" stroke="#fb923c" stroke-width="1.5" filter="url(#cardShadow)"/>\n',
    '  <text x="1212" y="762" font-family="', FONT_DISP, '" font-size="34" font-weight="800" fill="#fb923c">16,567</text>\n',
    '  <text x="1212" y="796" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_300, '">Rduckvep tests (signed, no -unsigned)</text>\n'
  )

  svg_shell(
    body, "03 / 04",
    "DUCKVEP 2.0  ·  CAPABILITIES & CONFORMANCE",
    "Verified Against Ensembl VEP 116.3. Built for SQL.",
    "Honest side-by-side comparison and deterministic differential conformance across 11 campaigns"
  )
}

make_card_4_sql_flags <- function() {
  pairs <- data.frame(
    flag = c(
      "--mane / --mane_select",
      "--canonical",
      "--pick / --per_gene",
      "--hgvs --distance 5000",
      "filter_vep",
      "--regulatory",
      "--refseq / --merged",
      "--plugin NMD / LoF"
    ),
    sql = c(
      "t.mane_select_refseq, t.mane_plus_clinical_refseq",
      "(t.transcript_flags & 1) != 0",
      "QUALIFY row_number() OVER (PARTITION BY event_index ...) = 1",
      "struct_pack(rich := true, hgvs := true, distance := 5000)",
      "WHERE a.impact IN ('HIGH', 'MODERATE') AND t.mane_select_refseq IS NOT NULL",
      "Bundled in duckvep_regulation_features (GRCh38 Ensembl & Merged)",
      "ATTACH 'homo_sapiens_merged_116_GRCh38.duckdb' (823K transcripts)",
      "nmd := true  +  native duckvep_lof_sql(...)"
    ),
    stringsAsFactors = FALSE
  )

  card_chunks <- vapply(seq_len(nrow(pairs)), function(i) {
    col <- if (i <= 4) 0 else 1
    row <- (i - 1) %% 4
    x <- 64 + col * 752
    y <- 192 + row * 108
    sprintf(
      paste0(
        '  <rect x="%d" y="%d" width="720" height="92" rx="14" fill="%s" stroke="#2b3872" stroke-width="1.4" filter="url(#cardShadow)"/>\n',
        '  <rect x="%d" y="%d" width="266" height="32" rx="7" fill="#2a1924" stroke="%s" stroke-width="1"/>\n',
        '  <text x="%d" y="%d" font-family="%s" font-size="14.5" font-weight="700" fill="#fca5a5">%s</text>\n',
        '  <text x="%d" y="%d" font-family="%s" font-size="16" font-weight="700" fill="%s">-&gt;</text>\n',
        '  <text x="%d" y="%d" font-family="%s" font-size="14.5" font-weight="700" fill="#34d399">PLAIN SQL</text>\n',
        '  <text x="%d" y="%d" font-family="%s" font-size="14.5" font-weight="600" fill="%s">%s</text>\n'
      ),
      x, y, NAVY,
      x + 18, y + 16, CORAL,
      x + 30, y + 37, FONT_MONO, esc(pairs$flag[i]),
      x + 298, y + 38, FONT_SANS, YELLOW,
      x + 328, y + 37, FONT_SANS,
      x + 18, y + 74, FONT_MONO, WHITE, esc(pairs$sql[i])
    )
  }, character(1))

  body <- paste0(
    paste(card_chunks, collapse = ""),
    '  <rect x="64" y="636" width="1472" height="184" rx="16" fill="#090d1f" stroke="', YELLOW, '" stroke-width="1.8" filter="url(#cardShadow)"/>\n',
    '  <text x="92" y="668" font-family="', FONT_SANS, '" font-size="14" font-weight="700" letter-spacing="1.6" fill="', YELLOW, '">SIGNED DUCKDB 2.0  ·  COPY DIRECTLY TO BGZF VCF</text>\n',
    '  <text x="92" y="704" font-family="', FONT_MONO, '" font-size="16.5" fill="', BLUE_LIGHT, '">INSTALL AND LOAD <tspan fill="', WHITE, '">duckvep</tspan> FROM <tspan fill="', YELLOW, '">rgenomicsetl</tspan>;</text>\n',
    '  <text x="92" y="734" font-family="', FONT_MONO, '" font-size="16.5" fill="#34d399">COPY (<tspan fill="', WHITE, '">SELECT chrom, pos, id, ref, alt, qual, filter, info, csq FROM annotated_vcf</tspan>)</text>\n',
    '  <text x="92" y="764" font-family="', FONT_MONO, '" font-size="16.5" fill="#34d399">TO <tspan fill="', YELLOW, '">\'cohort.annotated.vcf.gz\'</tspan> <tspan fill="', WHITE, '">(FORMAT csq, HEADER_VCF \'cohort.vcf.gz\', COMPRESSION \'bgzf\');</tspan></text>\n',
    '  <text x="92" y="798" font-family="', FONT_SANS, '" font-size="15.5" fill="', SLATE_400, '">Try it live in your browser (no install):  <tspan font-family="', FONT_MONO, '" fill="', BLUE_LIGHT, '">rgenomicsetl.github.io/DuckVEP/demo/</tspan></text>\n'
  )

  svg_shell(
    body, "04 / 04",
    "DUCKVEP 2.0  ·  ZERO EXTRA CLI FLAGS",
    "Every VEP CLI Flag Is Just Plain SQL",
    "MANE, canonical, --pick, filter_vep, --merged, and LOFTEE are ordinary columns, WHERE, and QUALIFY"
  )
}

cards <- list(
  "01_speed_and_memory" = make_card_1_speed(),
  "02_sql_composition_thesis" = make_card_2_composition(),
  "03_capabilities_and_conformance" = make_card_3_capabilities(),
  "04_cli_flags_to_sql" = make_card_4_sql_flags()
)

for (nm in names(cards)) {
  svg_path <- file.path(out_dir, paste0(nm, ".svg"))
  png_path <- file.path(out_dir, paste0(nm, ".png"))
  writeLines(cards[[nm]], svg_path, useBytes = TRUE)
  rsvg::rsvg_png(svg_path, png_path, width = 2400L, height = 1350L)
  cat("Rendered", png_path, "\n")
}
