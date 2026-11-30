# Phosphosite annotation functions (formerly phospho_functions.R)

# Example usage:
# get_list_phosphomarks("TSSRES(+79.97)LNQVDLDC(+57.02)AVATFDPPS(+79.97)")
# get_list_phosphosites("TSSRES(+79.97)LNQVDLDC(+57.02)AVATFDPPS(+79.97)", 10)
# get_list_residues("TSSRESLNQVDLDCAVATFDPPSDMESEAEDAPWSSDSLSR", "6, 20")
# paste_phosphosites("S, T", "10, 15")
# get_protein_sequence("O70593")

# Retrieve a protein sequence from the EBI Proteins API (needs internet access).
get_protein_sequence <- function(ac) {
  if (ac != "") {
    print(ac)
    requestURL <- paste("https://www.ebi.ac.uk/proteins/api/proteins/", as.character(ac), sep = "")
    r <- httr::GET(requestURL, httr::accept("application/xml"))
    try.test <- try(httr::stop_for_status(r), silent = TRUE)
    if (inherits(try.test, "try-error")) {
      return("")
    } else {
      xml <- xml2::read_xml(httr::content(r, as = "raw"))
      return((xml2::as_list(xml))$entry$sequence[[1]])
    }
  } else {
    return("")
  }
}

# Offsets that skip the "(+79.97)" marks (8 characters each) in a phosphopeptide.
# Other modification tags must be removed first. PEAKS allows at most 5 PTMs.
counter <- list(-1, -9, -17, -25, -33)

# Positions of the phosphorylated residues within the peptide, for example "6, 23"
get_list_phosphomarks <- function(phosphopept) {
  return(toString(unlist(lapply(seq_along(as.list(unlist(gregexpr('\\(', phosphopept)))), function(i)
    unlist(as.list(unlist(gregexpr('\\(', phosphopept)))[i]) + unlist(counter[i])))))
}

# Positions of the phosphorylated residues within the protein
get_list_phosphosites <- function(phosphopept, start) {
  if (start != "") {
    return(toString(unlist(lapply(seq_along(as.list(unlist(gregexpr('\\(', phosphopept)))), function(i)
      unlist(as.list(unlist(gregexpr('\\(', phosphopept)))[i]) + unlist(counter[i]))) + start - 1))
  } else {
    return("")
  }
}

# Residue letters at the given peptide positions, for example "SS"
get_list_residues <- function(pept, marks) {
  return(Biostrings::letter(pept, c(as.numeric(unlist(as.list(strsplit(marks, ", ")[[1]]))))))
}

# Combine residues and positions, for example c("S10", "T15")
paste_phosphosites <- function(res, site) {
  result <- unlist(lapply(seq_along(unlist(as.list(unlist(strsplit(res, ", "))))), function(i)
    paste(unlist(as.list(unlist(strsplit(res, ", ")))[i]), unlist(as.list(unlist(strsplit(site, ", ")))[i]), sep = "")))
  return(unlist(result))
}
