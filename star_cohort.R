# Build the pre-MELD liver waiting-list cohort from the OPTN STAR file.
# Reads LIVER_DATA.DAT from data/ and writes one row per patient to
# data/liver_cohort.rds. Prints aggregated counts only: under the OPTN
# data use agreement no patient-level record is printed or written outside data/.
#
# Cohort: adult (>= 18) candidates whose first liver registration falls between 1 Jan 1990 and
# 26 Feb 2002 (the day before MELD allocation), with no previous transplant and listed for the
# liver alone. Registrations of the same patient (PT_CODE) at several centres are merged into one
# episode, from the first listing to the first terminal event over all registrations:
#   cause 1: death on the list or removal as too sick to transplant (REM_CD 8, 13);
#   cause 2: deceased-donor liver transplant (DON_TY == "C");
#   cause 0: living-donor transplant, other removals, end of follow-up (26 Feb 2002 at the latest).
suppressPackageStartupMessages(library(data.table))
D <- "data/star/STAR_Delimited/Delimited Text File 202609/Liver/"
h <- readLines(paste0(D, "LIVER_DATA.htm"), warn = FALSE)
cols <- regmatches(h, regexpr("(?<=<td>)[A-Z0-9_]+(?=</td>)", h, perl = TRUE))
need <- c("PT_CODE", "WL_ID_CODE", "TRR_ID_CODE", "INIT_DATE", "END_DATE", "TX_DATE", "DEATH_DATE",
          "REM_CD", "INIT_AGE", "NUM_PREV_TX", "ABO", "DON_TY", "GENDER", "WLHR", "WLIN", "WLKI", "WLKP",
          "WLLU", "WLPA", "WLPI", "WLVC", "DGN_TCR", "INIT_STAT")
stopifnot(length(cols) == 419, all(need %in% cols))
L <- fread(paste0(D, "LIVER_DATA.DAT"), sep = "\t", header = FALSE, select = match(need, cols),
           col.names = need, colClasses = "character", na.strings = c("", "."), showProgress = FALSE)
cnt <- list(records = nrow(L))
pd <- function(s) as.IDate(s, tryFormats = c("%m/%d/%Y", "%Y-%m-%d", "%d%b%Y"), optional = TRUE)
for (v in c("INIT_DATE", "END_DATE", "TX_DATE", "DEATH_DATE")) set(L, j = v, value = pd(L[[v]]))
cnt$init_date_missing <- sum(is.na(L$INIT_DATE))

# value sets (aggregated) for the coding decisions
cat("DON_TY:", capture.output(print(L[, .N, by = DON_TY])), sep = "\n")
cat("multi-organ flag values (WLKI):", capture.output(print(L[, .N, by = WLKI])), sep = "\n")

L <- L[!is.na(INIT_DATE) & !is.na(PT_CODE)]
other <- c("WLHR", "WLIN", "WLKI", "WLKP", "WLLU", "WLPA", "WLPI", "WLVC")
L[, multi := Reduce(`|`, lapply(.SD, function(v) !is.na(v) & v %in% c("Y", "1"))), .SDcols = other]
setorder(L, PT_CODE, INIT_DATE)
L[, first := INIT_DATE == min(INIT_DATE), by = PT_CODE]
P <- L[, .(start = min(INIT_DATE), age = as.numeric(INIT_AGE[first][1]), prev = NUM_PREV_TX[first][1],
           abo = ABO[first][1], multi = any(multi), sex = GENDER[first][1], dgn = DGN_TCR[first][1],
           stat = INIT_STAT[first][1],
           # first liver transplant over all registrations of the patient
           tx = suppressWarnings(min(TX_DATE, na.rm = TRUE)),
           dd = DON_TY[which.min(replace(TX_DATE, is.na(TX_DATE), as.IDate("2100-01-01")))],
           # first death or too-sick removal
           dth = suppressWarnings(min(END_DATE[REM_CD %in% c("8", "13")], na.rm = TRUE)),
           err = all(REM_CD %in% c("10", "16")),
           last = suppressWarnings(max(END_DATE, na.rm = TRUE)),
           waiting = any(is.na(REM_CD))), by = PT_CODE]
cnt$patients <- nrow(P)
P <- P[start >= as.IDate("1990-01-01") & start <= as.IDate("2002-02-26")]; cnt$window <- nrow(P)
P <- P[!is.na(age) & age >= 18]; cnt$adult <- nrow(P)
P <- P[is.na(prev) | prev == "0"]; cnt$first_tx <- nrow(P)
P <- P[multi == FALSE]; cnt$liver_alone <- nrow(P)
P <- P[err == FALSE]; cnt$not_in_error <- nrow(P)
P[abo %in% c("A1", "A2"), abo := "A"]; P[abo %in% c("A1B", "A2B"), abo := "AB"]
P <- P[abo %in% c("O", "A", "B", "AB")]; cnt$known_abo <- nrow(P)
inf <- function(d) { d[!is.finite(d)] <- NA; d }
P[, `:=`(tx = inf(tx), dth = inf(dth), last = inf(last))]
P[, end := pmin(tx, dth, last, na.rm = TRUE)]
P[, cause := fifelse(!is.na(tx) & tx == end, fifelse(!is.na(dd) & dd == "C", 2L, 0L),
              fifelse(!is.na(dth) & dth == end, 1L, 0L))]
# Follow-up stops on 26 Feb 2002, the last day before MELD allocation: later exits, and candidates
# still on the list without an end date, are administratively censored on that day, so that the
# whole observation period is under the pre-MELD allocation rules.
meld <- as.IDate("2002-02-26")
cnt$no_end_date <- sum(is.na(P$end)); cnt$followup_after_meld <- sum(!is.na(P$end) & P$end > meld)
P[is.na(end) | end > meld, `:=`(end = meld, cause = 0L)]
cnt$with_end <- nrow(P)
P[, x := pmax(as.numeric(end - start), 0.5)]                  # day-0 exits set to half a day
P[, abo := factor(abo, levels = c("O", "A", "B", "AB"))]
P[, year := year(start)]
saveRDS(P[, .(x, cause, abo, age, sex, year, dgn, stat)], "data/liver_cohort.rds")
Sys.chmod("data/liver_cohort.rds", "600")
cat("\ncohort steps:\n"); print(unlist(cnt))
cat("\noutcome by blood group:\n"); print(P[, .N, by = .(abo, cause)][order(abo, cause)])
cat("\nfollow-up (days): quartiles\n"); print(quantile(P$x, c(.25, .5, .75)))
