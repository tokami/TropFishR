## Evaluate `expr` without console output and with plots sent to a null
## device, so tests don't print progress text or create Rplots.pdf.
## Warnings and errors still propagate.
quiet <- function(expr) {
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    res <- NULL
    utils::capture.output(res <- suppressMessages(expr))
    res
}

## Number of plot pages drawn while evaluating `expr`.
## Uses the pdf device (identical on all platforms) and reads the page count
## from the PDF's /Pages object. Counting png files is not reliable: some png
## devices (e.g. type = "Xlib") write a file even if nothing is drawn.
count_plot_pages <- function(expr) {
    file <- tempfile(fileext = ".pdf")
    on.exit(unlink(file), add = TRUE)
    grDevices::pdf(file)
    dev <- grDevices::dev.cur()
    utils::capture.output(suppressMessages(force(expr)))
    grDevices::dev.off(dev)
    bytes <- readBin(file, "raw", file.size(file))
    bytes[bytes == as.raw(0)] <- as.raw(32)
    txt <- rawToChar(bytes)
    count <- regmatches(txt, regexpr("/Type /Pages [^>]*/Count [0-9]+", txt,
                                     useBytes = TRUE))
    as.integer(sub(".*/Count ", "", count, useBytes = TRUE))
}

## Mark a test that documents a known bug. The test body is the correct
## expectation; remove the skip_known_bug() line once the bug is fixed.
## Set TROPFISHR_KNOWN_BUGS=true to run these tests instead of skipping them.
skip_known_bug <- function(description) {
    if (!identical(Sys.getenv("TROPFISHR_KNOWN_BUGS"), "true")) {
        skip(paste("Known bug:", description))
    }
}
