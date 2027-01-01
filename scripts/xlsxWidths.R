# Column widths of the report workbooks. Sourced by the report scripts,
# which attach the tidyverse.
#
# column_widths(df, filter) gives one width per column of df, for
# openxlsx::setColWidths(). A width is the larger of
#   - the bold header, plus 3 units if the header row has filter buttons
#     (filter = TRUE), else 1.5;
#   - the widest value of all rows, plus 1.5;
# and at most 60: a wider column is cut off by design.
#
# An Excel width unit is the width of one digit in the base font, Arial 10
# in every workbook. Text is measured with the metrics of Helvetica, which
# are those of Arial, and divided by the width of "0". openxlsx adds 0.71
# to every width when it saves the file.

column_widths <- function(df, filter) {
  HEADER_PAD <- if (filter) 3 else 1.5
  VALUE_PAD <- 1.5
  MAX_WIDTH <- 60

  # A number as a cell of format General shows it when the column is wide
  # enough: at most 11 characters with the decimal point, without the
  # sign, and scientific notation from 1e11 and for small numbers that do
  # not fit.
  general <- function(x) {
    size <- abs(x)
    int_digits <- if_else(size < 1, 1, floor(log10(pmax(size, 1))) + 1)
    plain <- sprintf("%.*f", as.integer(pmax(0, 10 - int_digits)), x)
    plain <- if_else(str_detect(plain, "\\."), str_remove(plain, "\\.?0+$"), plain)
    sci <- str_remove(sprintf("%.5E", x), "\\.?0+(?=E)")
    use_sci <- size >= 1e11 | (size > 0 & size < 1e-4 & abs(as.numeric(plain) - x) > size * 1e-9)
    if_else(use_sci, sci, plain)
  }

  # The texts a column shows. Only types with a known display are allowed.
  shown <- function(x, name) {
    x <- unique(x[!is.na(x)])
    if (is.character(x) || is.factor(x) || is.logical(x)) {
      as.character(x)
    } else if (is.numeric(x) && !is.object(x)) {
      c(general(x[is.finite(x)]), if (any(is.infinite(x))) "#NUM!")
    } else {
      stop("column_widths: no display rule for column ", name, " of class ",
           str_c(class(x), collapse = "/"), call. = FALSE)
    }
  }

  # No file is written. Kerning is off: Excel does not kern cell text.
  pdf(NULL, family = "Helvetica", useKerning = FALSE)
  on.exit(dev.off())
  plot.new()
  digit <- strwidth("0", units = "inches")
  # Widest text in digits, 0 if there is none. A character outside ASCII
  # may not be in the font metrics; it is measured as the wide letter W.
  widest <- function(text, font) {
    text <- str_replace_all(text, "[^\\n -~]", "W")
    max(0, strwidth(text, units = "inches", font = font)) / digit
  }

  imap_dbl(as.list(df), \(x, name) {
    min(MAX_WIDTH, max(widest(name, font = 2) + HEADER_PAD,
                       widest(shown(x, name), font = 1) + VALUE_PAD))
  }) |> unname()
}
