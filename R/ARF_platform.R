
# Copyright (C) 2026  Ferhat Alkan & Edwin Sakyi Kyei-Baffour
#
#   This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

#' Read the input tsv file for sample data
#' @description This function allows you to read the tab-separated ARF-samples file, returning a dataframe.
#' @param samplesFile Sample data file that describes file locations and sample groupings. A tab-separated TSV
#'   with at minimum the columns: \code{sampleName} (unique identifier), \code{bedGraphFile} (path to bedGraph
#'   or BAM alignment file), and \code{group} (condition/treatment label). Optional columns include
#'   \code{taggedRP} and \code{ribosomeIsolation}.
#' @return A data.frame with one row per sample. Columns correspond to those in the TSV. Row names are set
#'   to the sample names (first column).
#' @seealso \code{\link{dripARF}}, \code{\link{dricARF}}
#' @keywords Reader Input Samples
#' @export
#' @examples
#' \dontrun{
#' read_ARF_samples_file("samples.txt")
#' read_ARF_samples_file("samples.tsv")
#' }
read_ARF_samples_file <- function(samplesFile){
  samples_df <- read.csv(file = samplesFile, header = TRUE, sep = "\t", comment.char = "#", stringsAsFactors = FALSE)
  rownames(samples_df) <- samples_df[,1]
  return(samples_df)
}

#' Organism Check
#' @description Check if the organism code is valid for built-in ARF analysis. Valid codes are
#'   \code{'hs'} (Homo sapiens, human), \code{'mm'} (Mus musculus, mouse), and \code{'sc'}
#'   (Saccharomyces cerevisiae, yeast). When an invalid code is supplied, the function prints a
#'   message listing these options and also displays available PDB structure IDs grouped by species,
#'   which can be used as input to \code{ARF_parse_PDB_ribosome()} for custom organism analyses.
#' @param organism Organism abbreviation. Pass \code{"hs"} for human, \code{"mm"} for mouse, and
#'   \code{"sc"} for yeast.
#' @return Logical. \code{TRUE} if the organism code is valid (\code{'hs'}, \code{'mm'}, or
#'   \code{'sc'}). \code{FALSE} otherwise, printing a message that lists supported organisms and
#'   available PDB structures grouped by species.
#' @keywords ARF Organism dripARF dricARF
#' @export
#' @examples
#' \dontrun{
#' ARF_check_organism("hs")
#' }
ARF_check_organism <- function(organism) {
  if (!(organism %in% c("hs","mm","sc"))) {
    #,"rm","op","ch"))) {
    
    message("Choose a valid organism. hs (Homo sapiens, human), mm (Mus musculus, mouse), sc (Sacchramyces cerivisae)
          or run ARF_parse_PDB_ribosome() with your PDB id and pass its output file to the required function.\n")
    
    ribosome_PDBs <- list(tobacco=c("8B2L"), tomato=c("7QIZ"), wheat=c("4V7E"),
                          Staphylococcus_aureus=c("6S0X","6S13"),
                          Bacillus_subtilis=c("3J9W"),
                          ecoli=c("4V9D","7UG7","7OTC","7TOS","6XZA","6XZB","7K00"),
                          Thermus_thermophilus=c("6QNQ","6QNR"),
                          Tetrahymena_thermophila=c("4V8P","4BTS"),
                          yeast=c("5M1J","4V88","7NRD","7NRC","6SNT","7TOP","7TOO","6T4Q","6T7I","6T7T"),
                          human=c("6QZP", "6Y0G", "6Y2L", "6Y57","5AJ0","7F5S","7TQL","4V6X"),
                          rabbit=c("7QWQ","7QWS","7QWR","7ZJX","7ZJW","7UCK","7UCJ","7TOR","7TOQ"),
                          drosophila=c("4V6W","6XU6")
                          )
    
    # print("Choose a valid organism. hs (Homo sapiens, human), mm (Mus musculus, mouse), rm (rhesus macaque, Macaca mulatta),
    #       op (grey short-tailed opossum, Monodelphis domestica), ch (chicken, red junglefowl, Gallus gallus) etc.")
    return(FALSE)
  }
  return(TRUE)
}

#' Parse 3D Ribosome data from PDB
#' @description Downloads a CIF structure file from RCSB for the given PDB ID (or uses a supplied CIF
#'   file), extracts rRNA N1 atom coordinates and ribosomal protein (RP) alpha-carbon coordinates, and
#'   computes the minimum Euclidean distance (in Angstroms) from each rRNA position to each RP. Returns
#'   a proximity matrix and writes two CSV output files.
#' @param species ID for the species to be analyzed, e.g. \code{"human"} or \code{"hs"}.
#' @param PDBid ID for the 3D structure from RCSB, e.g. \code{"4V6X"} for human.
#' @param PDB_file Path to a locally supplied CIF file for the 3D ribosome (optional; downloaded
#'   automatically if not provided).
#' @param rRNAs_file Path to a rRNA FASTA file previously generated by ARF for this structure
#'   (optional; downloaded automatically from RCSB if not provided).
#' @param PDB_chains_2_RP_nomenclature Alternative data.frame mapping chain IDs to RP names and new
#'   nomenclature. Required columns: \code{ID}, \code{RP_name}, \code{RP_new}, \code{chainID}.
#'   If \code{NULL}, the built-in ARF nomenclature map is used for supported PDB IDs.
#' @param download_directory Directory for downloaded CIF and FASTA files (default: \code{getwd()}).
#' @param method Analysis method to use. Default: \code{"dripARF_minDistances"}, which calculates
#'   minimum rRNA-to-RP Euclidean distances. No other options are currently implemented.
#' @param out_prefix Prefix for the output CSV filenames (default: \code{"Ribosome.3D"}).
#' @param duplication_resolve Function used to resolve duplicated chains (default: \code{min},
#'   i.e. take the minimum distance across duplicate chains).
#' @return A data.frame (\code{RP_proximity_df}) with rows = rRNA positions (row names formatted as
#'   \code{rRNA_resno}) and columns = ribosomal protein names, containing minimum Euclidean distances
#'   (Angstroms) from each rRNA N1 atom to each RP alpha-carbon. Three CSV files are also written:
#'   \code{<out_prefix>.<PDBid>.ARF.minimum_distances.csv} (long format),
#'   \code{<out_prefix>.<PDBid>.ARF.minDist_matrix.csv} (wide matrix), and
#'   \code{<out_prefix>.<PDBid>.ARF.rRNA_resno_map.csv} (mapping of resolved auth residue numbers
#'   to sequential FASTA positions; auto-detected by \code{ARF_convert_Ribo3D_pos()}).
#' @seealso \code{\link{ARF_convert_Ribo3D_pos}}, \code{\link{dripARF_get_RP_proximity_sets}}
#' @keywords PDB ribosome 3D distances
#' @export
#' @examples
#' \dontrun{
#' ARF_parse_PDB_ribosome("hs", "4V6X")
#' }
ARF_parse_PDB_ribosome <- function(species, PDBid, PDB_file=NULL, rRNAs_file=NULL, PDB_chains_2_RP_nomenclature=NULL,
                                   download_directory=getwd(), method="dripARF_minDistances", out_prefix="Ribosome.3D",
                                   duplication_resolve=min) {
  
  # dplyr hack for %>%
  `%>%` <- magrittr::`%>%`
  
  # For resolving nomenclature
  if(!is.null(PDB_chains_2_RP_nomenclature)) {
    chainData <- PDB_chains_2_RP_nomenclature
    if(sum(c("RP_new","RP_name","chainID")%in%colnames(chainData))!=3)
      stop(paste("Given nomenclature data.frame is incomplete."))
  } else if(PDBid %in% RP_nomenclature_map$PDB_id){
    chainData <- RP_nomenclature_map %>% dplyr::filter(PDB_id==PDBid)
  } else
    stop(paste("PDB_id", PDB_id, "is not within the default nomenclature, please provide nomenclature data.frame for this run."))
  
  # do we need to read in the cif?
  if (is.null(PDB_file)){
    #bio3d::get.pdb(ids = c(PDBid), format = 'cif')
    PDB_file <- paste0(download_directory,"/",PDBid,".cif")
    # bio3d::get.seq(ids = c(PDBid), outfile = seq_file, db = "pdb")
    utils::download.file(paste0("https://files.rcsb.org/download/",PDBid,".cif"),PDB_file)
  }
  if (is.null(rRNAs_file)){
    utils::download.file(paste0("https://www.rcsb.org/fasta/entry/",PDBid),paste0(download_directory,"/",PDBid,".fasta"))
    seq_set <- Biostrings::readBStringSet(filepath = paste0(download_directory,"/",PDBid,".fasta"))

    seqs <- data.frame(do.call(rbind, strsplit(names(seq_set), split = "|",fixed=T)),stringsAsFactors = F)
    colnames(seqs) <- c("ID","chain_info","RP","organism")
    seqs$chainID <- sapply(seqs$chain_info, 
                           FUN = function(x){
                             split_out <- c()
                             splittedx <- strsplit(x,split = ",",fixed = T)[[1]]
                             for (split in splittedx){
                               if(grepl(pattern = "auth", x = split, fixed = T)){
                                 splitted <- strsplit(gsub(pattern = "\\[|\\]",replacement = " ",split), split = " ", fixed=T)[[1]]
                                 newx <- splitted[which(splitted=="auth")+1]
                               }else{
                                 newx <- gsub(pattern = "Chains*\\s*", replacement = '', split)
                               }
                               split_out <- c(split_out, newx)
                             }
                             return(paste(unique(split_out),collapse = ","))
                           })
    seqs$chainType <- sapply(seqs$chainID,
                              FUN = function(x){
                                split_out <- c()
                                splittedx <- strsplit(x, split = ",", fixed = T)[[1]]
                                for (split in splittedx){
                                  if (split == "") next
                                  # exact token match: split must equal one of the
                                  # comma-separated tokens in chainData$chainID
                                  chain_match <- vapply(chainData$chainID, function(cid)
                                    split %in% strsplit(cid, ",", fixed = TRUE)[[1]],
                                    logical(1))
                                  if (any(chain_match))
                                    split_out <- c(split_out, chainData$RP_new[chain_match])
                                }
                                return(paste(unique(split_out), collapse = ","))
                              })
    rRNAs_indexes <- which(grepl(pattern = "rRNA", x = seqs$chainType, fixed = T))
    rRNA_seq_set <- Biostrings::BStringSet(seq_set[rRNAs_indexes])
    names(rRNA_seq_set) <- seqs$chainType[rRNAs_indexes]
    Biostrings::writeXStringSet(rRNA_seq_set,paste0(download_directory,"/",PDBid,".rRNAs.fasta"))
  } else{
    rRNA_seq_set <- Biostrings::readBStringSet(rRNAs_file)
  }
  
  message("Starting 3D analysis!\n")
  
  # which RNA atom to use - N1 is a good choice
  RNA_atom <- "N1"
  ## Read in PDB file (of ribosome) ##
  PDB_data <- bio3d::read.cif(PDB_file)
  # make a dataframe of all the atoms
  PDB_dataframe <- data.frame(PDB_data[["atom"]],stringsAsFactors = F)
  
  # add chain data to PDB dataframe
  chainData_resolved <- NULL
  for (i in 1:dim(chainData)[1]){
    for (split in strsplit(x = chainData$chainID[i], split = ",", fixed = T))
      chainData_resolved <- rbind(chainData_resolved, data.frame(RP=chainData$RP_new[i], chain=split, stringsAsFactors = F))
  }
  PDB_dataframe <- PDB_dataframe %>% 
    dplyr::left_join(chainData_resolved)
  
  # and just alpha carbon atoms
  alphaCarbons <- dplyr::filter(PDB_dataframe, elety == "CA") %>%
    dplyr::select(x, y, z, RP, protein_chain=chain)
  
  # and and chosen reference atom
  rRNA_data <- dplyr::filter(PDB_dataframe, elety == RNA_atom) %>%
    dplyr::select(x, y, z, RP, resno, RNA_chain=chain)%>%
    dplyr::filter(RP%in%names(rRNA_seq_set))
  
  message("Cif file preprocessing done!\n")
  ########## find distances ############
  # Iterate through all RNA atom
  FinalData <- do.call(dplyr::bind_rows, 
                       lapply(1:nrow(rRNA_data), 
                              FUN = function(k){
                                if(k %% 100 == 1){
                                  message("\rCalculating RP-rRNA distances % ", round(100*k/nrow(rRNA_data)), appendLF = FALSE)
                                  flush.console() 
                                }
                                
                                rna_x <- rRNA_data$x[k]
                                rna_y <- rRNA_data$y[k]
                                rna_z <- rRNA_data$z[k]
                                RNA_res <- rRNA_data$resno[k]
                                RNA <- rRNA_data$RP[k]
                                RNA_chain <- rRNA_data$RNA_chain[k]
                                
                                filtered_distances <- alphaCarbons %>% 
                                  dplyr::mutate(distance = ((x-rna_x)^2 + (y-rna_y)^2 + (z-rna_z)^2)^(0.5)) %>%
                                  dplyr::group_by(protein_chain) %>%
                                  dplyr::filter(distance == min(distance)) %>%
                                  dplyr::mutate(RNA_residue = RNA_res,
                                         RNA_chain = RNA_chain,
                                         RNA_molecule = RNA)
                                
                                return(filtered_distances)
                              }))
  FinalData_clean <- FinalData[,which(!colnames(FinalData)%in%c("x","y","z"))]%>%
    dplyr::filter(RP!="",RNA_molecule!="")%>%
    dplyr::group_by(RP, RNA_molecule, RNA_residue)%>%
    dplyr::summarize(distance=duplication_resolve(distance))%>%
    dplyr::ungroup()%>%dplyr::arrange(RP,RNA_molecule,RNA_residue)
  
  readr::write_csv(FinalData_clean, paste0(out_prefix,".",PDBid, ".ARF.minimum_distances.csv"))

  # Build auth_resno → seq_id map from _pdbx_poly_seq_scheme.
  # seq_id counts every entity residue (resolved or not), matching the RCSB FASTA.
  # Using seq_along(resolved N1 atoms) is wrong when the FASTA contains positions
  # for unresolved residues.
  cif_lines <- readLines(PDB_file, warn = FALSE)
  hdr_idx   <- grep("^_pdbx_poly_seq_scheme\\.", cif_lines)
  auth_to_seqid <- list()
  if (length(hdr_idx) > 0) {
    col_names  <- trimws(sub("^_pdbx_poly_seq_scheme\\.", "", cif_lines[hdr_idx]))
    seq_id_col <- which(col_names == "seq_id")
    auth_col   <- which(col_names == "auth_seq_num")
    strand_col <- which(col_names == "pdb_strand_id")
    if (length(seq_id_col) && length(auth_col) && length(strand_col)) {
      data_start <- max(hdr_idx) + 1L
      data_lines <- cif_lines[data_start:length(cif_lines)]
      end_at <- grep("^#|^loop_|^_", data_lines)
      if (length(end_at)) data_lines <- data_lines[seq_len(min(end_at) - 1L)]
      data_lines <- data_lines[nzchar(trimws(data_lines))]
      for (ln in data_lines) {
        p     <- strsplit(trimws(ln), "\\s+")[[1]]
        ncols <- max(seq_id_col, auth_col, strand_col)
        if (length(p) < ncols) next
        auth_v <- suppressWarnings(as.integer(p[auth_col]))
        seq_v  <- suppressWarnings(as.integer(p[seq_id_col]))
        if (is.na(auth_v) || is.na(seq_v)) next
        ch <- p[strand_col]
        if (is.null(auth_to_seqid[[ch]])) auth_to_seqid[[ch]] <- integer(0)
        auth_to_seqid[[ch]][as.character(auth_v)] <- seq_v
      }
    }
  }

  # Write companion file: auth_resno → fasta_pos (= poly_seq_scheme seq_id).
  resno_map <- do.call(rbind, lapply(unique(rRNA_data$RP), function(rna) {
    sub_df   <- rRNA_data[rRNA_data$RP == rna, ]
    auth_pos <- sort(unique(sub_df$resno))
    chains   <- unique(sub_df$RNA_chain)
    fasta_pos <- vapply(auth_pos, function(a) {
      for (ch in chains) {
        v <- auth_to_seqid[[ch]][as.character(a)]
        if (!is.null(v) && !is.na(v)) return(v)
      }
      NA_integer_
    }, integer(1))
    if (all(is.na(fasta_pos))) fasta_pos <- seq_along(auth_pos)
    data.frame(RNA_molecule = rna, auth_resno = auth_pos,
               fasta_pos = fasta_pos, stringsAsFactors = FALSE)
  }))
  readr::write_csv(resno_map, paste0(out_prefix,".",PDBid, ".ARF.rRNA_resno_map.csv"))
  
  RP_proximity_df <- reshape2::dcast(FinalData_clean, RNA_molecule+RNA_residue~RP, 
                                     value.var="distance", fun.aggregate = duplication_resolve)
  colnames(RP_proximity_df)[1:2] <- c("rRNA","resno")
  RP_proximity_df[RP_proximity_df == -Inf] <- NA
  RP_proximity_df[RP_proximity_df == Inf] <- NA
  rownames(RP_proximity_df) = paste(RP_proximity_df$rRNA, RP_proximity_df$resno, sep = "_")
  
  readr::write_csv(RP_proximity_df, paste0(out_prefix,".",PDBid, ".ARF.minDist_matrix.csv"))
  return(RP_proximity_df)
}


# --- internal helpers for preset rRNA name ↔ extdata FASTA name mapping ------

# preset RP_proximity_df rRNA name → extdata FASTA sequence name
.preset_rRNA_to_extdata <- function(organism) {
  switch(organism,
    hs = c(rRNA_28S  = "human_28S",  rRNA_18S  = "human_18S",
           rRNA_5.8S = "human_5.8S", rRNA_5S   = "human_5S"),
    mm = c(`NR_003279.1` = "NR_003279.1", `NR_003278.3` = "NR_003278.3",
           `NR_003280.2` = "NR_003280.2", `NR_030686.1` = "NR_030686.1"),
    sc = c(rRNA_25S  = "rRNA_25S",   rRNA_18S  = "rRNA_18S",
           rRNA_5.8S = "rRNA_5.8S",  rRNA_5S   = "rRNA_5S"),
    NULL
  )
}

# extdata FASTA name → standard liftover ID used by dricARF_liftover_collision_sets
.extdata_to_standard_id <- function(organism) {
  switch(organism,
    hs = c(human_28S  = "28S",  human_18S  = "18S",
           human_5.8S = "5.8S", human_5S   = "5S"),
    mm = c(`NR_003279.1` = "28S",  `NR_003278.3` = "18S",
           `NR_003280.2` = "5.8S", `NR_030686.1` = "5S"),
    sc = c(rRNA_25S  = "28S",   rRNA_18S  = "18S",
           rRNA_5.8S = "5.8S",  rRNA_5S   = "5S"),
    NULL
  )
}

# Returns TRUE when user FASTA rRNA names do not appear in RP_proximity_df$rRNA
.detect_rRNA_mismatch <- function(RP_proximity_df, rRNAs_fasta) {
  preset_rRNAs <- unique(na.omit(RP_proximity_df$rRNA))
  preset_rRNAs <- preset_rRNAs[!preset_rRNAs %in% "tRNA"]
  user_rRNAs   <- sapply(
    sapply(names(Biostrings::readBStringSet(rRNAs_fasta, use.names = TRUE)),
           strsplit, split = " ", fixed = TRUE),
    "[", 1
  )
  !any(user_rRNAs %in% preset_rRNAs)
}

# Remap RP_proximity_df and gsea_sets_RP from preset coordinates to user FASTA
# coordinates via ClustalW alignment of the bundled extdata rRNAs.
# rRNA_pairs (optional): list of c(standard_id, user_rRNA_name), e.g. c("28S","myOrg_28S").
# Returns list(RP_proximity_df, gsea_sets_RP).
.remap_rp_proximity_to_fasta <- function(organism, RP_proximity_df, gsea_sets_RP,
                                          rRNAs_fasta, rRNA_pairs = NULL) {

  preset_to_extdata <- .preset_rRNA_to_extdata(organism)
  extdata_to_std    <- .extdata_to_standard_id(organism)

  extdata_fa <- system.file("extdata", switch(organism,
    hs = "4V6X_human_rRNAs.fa",
    mm = "mouse_rRNAs.fa",
    sc = "6T7I_yeast_rRNAs.fa"
  ), package = "ARF")

  src_rRNAs <- Biostrings::readBStringSet(extdata_fa, use.names = TRUE)
  names(src_rRNAs) <- sapply(sapply(names(src_rRNAs), strsplit, split = " ", fixed = TRUE), "[", 1)
  src_rRNAs <- Biostrings::RNAStringSet(chartr("TtXx", "UuNn", as.character(src_rRNAs)))
  src_rRNAs <- src_rRNAs[names(src_rRNAs) %in% names(extdata_to_std)]

  tgt_rRNAs <- Biostrings::readBStringSet(rRNAs_fasta, use.names = TRUE)
  names(tgt_rRNAs) <- sapply(sapply(names(tgt_rRNAs), strsplit, split = " ", fixed = TRUE), "[", 1)
  tgt_rRNAs <- Biostrings::RNAStringSet(chartr("TtXx", "UuNn", as.character(tgt_rRNAs)))

  # Build pairs in extdata-name format
  if (is.null(rRNA_pairs) || length(rRNA_pairs) == 0L) {
    src_tmp <- tempfile(fileext = ".fa")
    on.exit(unlink(src_tmp), add = TRUE)
    Biostrings::writeXStringSet(src_rRNAs, src_tmp)
    pairs_raw <- auto_pair_rRNAs(src_tmp, rRNAs_fasta)
  } else {
    # user passed standard IDs (28S, 18S, …) — convert to extdata names
    std_to_extdata <- setNames(names(extdata_to_std), extdata_to_std)
    pairs_raw <- lapply(rRNA_pairs, function(p) {
      ext_nm <- std_to_extdata[p[1]]
      if (is.na(ext_nm)) return(NULL)
      c(unname(ext_nm), p[2])
    })
    pairs_raw <- pairs_raw[!sapply(pairs_raw, is.null)]
  }

  # Build alignment-based position vectors via ClustalW
  pos_vec  <- list()  # extdata_name → integer vec indexed by src position
  name_vec <- c()     # extdata_name → user rRNA name

  for (pair in pairs_raw) {
    src_nm <- pair[1]; tgt_nm <- pair[2]
    if (!src_nm %in% names(src_rRNAs)) {
      warning("Liftover: source '", src_nm, "' not in extdata FASTA; skipped.", call. = FALSE)
      next
    }
    if (!tgt_nm %in% names(tgt_rRNAs)) {
      warning("Liftover: target '", tgt_nm, "' not in user FASTA; skipped.", call. = FALSE)
      next
    }
    aln <- strsplit(as.character(
      msa::msaClustalW(Biostrings::RNAStringSet(c(src_rRNAs[src_nm], tgt_rRNAs[tgt_nm])))@unmasked
    ), split = "")
    vec <- integer(length(aln[[1]])); spos <- 0L; tpos <- 0L
    for (i in seq_along(aln[[1]])) {
      if (aln[[2]][i] != "-") tpos <- tpos + 1L
      if (aln[[1]][i] != "-") {
        spos <- spos + 1L
        vec[spos] <- if (aln[[2]][i] != "-") tpos else NA_integer_
      }
    }
    pos_vec[[src_nm]]  <- vec[seq_len(spos)]
    name_vec[[src_nm]] <- tgt_nm
  }

  if (length(pos_vec) == 0L) {
    warning("rRNA liftover produced no aligned pairs; preset data used unchanged.", call. = FALSE)
    return(list(RP_proximity_df = RP_proximity_df, gsea_sets_RP = gsea_sets_RP))
  }

  extdata_to_preset <- setNames(names(preset_to_extdata), unname(preset_to_extdata))

  # Remap RP_proximity_df rows
  remapped_rows <- lapply(names(pos_vec), function(ext_nm) {
    preset_nm <- extdata_to_preset[[ext_nm]]
    tgt_nm    <- name_vec[[ext_nm]]
    rows <- RP_proximity_df[!is.na(RP_proximity_df$rRNA) & RP_proximity_df$rRNA == preset_nm,
                            , drop = FALSE]
    if (nrow(rows) == 0L) return(NULL)
    pv      <- pos_vec[[ext_nm]]
    new_res <- pv[rows$resno]
    keep    <- !is.na(new_res)
    rows    <- rows[keep, , drop = FALSE]
    rows$resno <- new_res[keep]
    rows$rRNA  <- tgt_nm
    rows
  })

  rna_preset_names <- names(preset_to_extdata)
  non_rRNA_rows <- RP_proximity_df[
    is.na(RP_proximity_df$rRNA) | !RP_proximity_df$rRNA %in% rna_preset_names,
    , drop = FALSE
  ]
  new_RP <- do.call(rbind, c(list(non_rRNA_rows), remapped_rows[!sapply(remapped_rows, is.null)]))
  rownames(new_RP) <- paste(new_RP$rRNA, new_RP$resno, sep = "_")

  # Remap gsea_sets_RP gene names (format: rRNA_name_position)
  gene_map <- unlist(lapply(names(pos_vec), function(ext_nm) {
    preset_nm <- extdata_to_preset[[ext_nm]]
    tgt_nm    <- name_vec[[ext_nm]]
    pv        <- pos_vec[[ext_nm]]
    valid     <- !is.na(pv)
    setNames(paste0(tgt_nm,    "_", pv[valid]),
             paste0(preset_nm, "_", which(valid)))
  }))

  new_gsea_RP <- gsea_sets_RP
  idx <- new_gsea_RP$gene %in% names(gene_map)
  new_gsea_RP$gene[idx] <- gene_map[new_gsea_RP$gene[idx]]
  # Drop entries that are rRNA-position genes but had no aligned target position
  # (gap positions that keep their stale preset name and would never match coverage data)
  preset_rRNA_prefix_re <- paste0(
    "^(", paste(gsub(".", "\\.", names(preset_to_extdata), fixed = TRUE), collapse = "|"), ")_[0-9]+$"
  )
  unmapped_rRNA <- !idx & grepl(preset_rRNA_prefix_re, new_gsea_RP$gene)
  new_gsea_RP   <- new_gsea_RP[!unmapped_rRNA, , drop = FALSE]

  # Return pairs used (standard-ID format) so callers can avoid re-running alignment
  pairs_used <- lapply(names(name_vec), function(ext_nm) {
    c(extdata_to_std[[ext_nm]], name_vec[[ext_nm]])
  })

  list(RP_proximity_df = new_RP, gsea_sets_RP = new_gsea_RP, rRNA_pairs_used = pairs_used)
}


#' Automatically pair rRNA sequences between two FASTAs by alignment score
#'
#' For each rRNA in \code{source_fasta}, aligns it against every sequence in
#' \code{target_fasta} using global pairwise alignment and returns the
#' best-matching target as a pair. Used as the default when \code{rRNA_pairs = NULL}
#' in \code{\link{ARF_build_collision_sets}}, \code{\link{dricARF_build_SASA_set}},
#' and \code{\link{ARF_convert_Ribo3D_pos}}.
#'
#' @param source_fasta Character. Path to the source rRNA FASTA file.
#' @param target_fasta Character. Path to the target rRNA FASTA file.
#'
#' @return A list of two-element character vectors \code{c(source_name, target_name)},
#'   one per sequence in \code{source_fasta}, in the same format as the
#'   \code{rRNA_pairs} argument accepted by the pipeline functions.
#'
#' @examples
#' auto_pair_rRNAs(
#'   system.file("extdata", "4V6X_human_rRNAs.fa", package = "ARF"),
#'   system.file("extdata", "mouse_rRNAs.fa", package = "ARF"))
#' @export
auto_pair_rRNAs <- function(source_fasta, target_fasta) {
    source_seqs <- Biostrings::readBStringSet(source_fasta)
    target_seqs <- Biostrings::readBStringSet(target_fasta)

    multi_word <- c(names(source_seqs), names(target_seqs))
    multi_word <- multi_word[grepl(" ", multi_word, fixed = TRUE)]
    if (length(multi_word) > 0L)
        message("auto_pair_rRNAs: the following FASTA headers contain spaces; ",
                "only the first word is used for matching:\n",
                paste(" ", multi_word, collapse = "\n"))

    names(source_seqs) <- vapply(
        strsplit(names(source_seqs), " ", fixed = TRUE), `[`, character(1L), 1L
    )
    names(target_seqs) <- vapply(
        strsplit(names(target_seqs), " ", fixed = TRUE), `[`, character(1L), 1L
    )

    to_rna <- function(x) {
        Biostrings::RNAStringSet(
            gsub("[^ACGUacguRYSWKMBDHVNryswkmbdhvn]", "N",
                 chartr("TtXx", "UuNn", as.character(x)))
        )
    }
    source_rna <- to_rna(source_seqs)
    target_rna <- to_rna(target_seqs)

    pairs <- lapply(names(source_rna), function(src) {
        scores <- vapply(names(target_rna), function(tgt) {
            Biostrings::pairwiseAlignment(
                pattern   = source_rna[[src]],
                subject   = target_rna[[tgt]],
                type      = "global",
                scoreOnly = TRUE
            )
        }, numeric(1L))
        best <- names(scores)[which.max(scores)]
        c(src, best)
    })

    message("Auto-paired rRNAs:")
    for (p in pairs) message("  ", p[1L], " <-> ", p[2L])

    pairs
}


#' Convert 3D ribosome distance file to target organism through rRNA alignments
#'
#' Aligns rRNAs from the source organism (used to generate the distance file) and a target
#' organism, then lifts over source-species 3D ribosome data to target-organism rRNA coordinates
#' via pairwise alignment. Short gaps (< 5 positions) in the target coordinates are filled by
#' linear interpolation of adjacent distances.
#'
#' @param source_distance_file Path to the \code{XXX.ARF.minimum_distances.csv} file generated by
#'   \code{ARF_parse_PDB_ribosome()} for the source 3D ribosome.
#' @param source_rRNAs_fasta FASTA file containing the rRNA sequences of the source organism.
#' @param target_species ID string for the target species, e.g. \code{"mm"}, \code{"sc"}, \code{"dm"}.
#' @param target_rRNAs_fasta FASTA file for the rRNAs of the target organism. Should be the same file
#'   used in rRNA fragment alignment.
#' @param rRNA_pairs List of 2-element character vectors matching source rRNA IDs to target rRNA IDs,
#'   e.g. \code{list(c("rRNA_28S", "dm_28S"), c("rRNA_18S", "dm_18S"))}. When \code{NULL} (default),
#'   pairs are detected automatically via \code{\link{auto_pair_rRNAs}}. Sequences with identical names
#'   in source and target are always added automatically regardless of this argument.
#' @param source_positions Named list of position vectors to convert (alternative input when
#'   \code{type='positionset'}).
#' @param source_sets GSEA sets data.frame to convert, with \code{"ont"} and \code{"gene"} columns
#'   (alternative input).
#' @param type Which output to return. Currently \code{'distances'} (returns wide
#'   \code{RP_proximity_df}) or \code{'positionset'} (returns a named list of target position vectors).
#' @param source_cif_file Optional fallback path to the mmCIF (.cif) file for the source structure,
#'   used only when no \code{rRNA_resno_map.csv} companion file is found alongside the distance CSV.
#'   Structures parsed with the current version of \code{ARF_parse_PDB_ribosome()} automatically
#'   produce the companion file, making this parameter unnecessary. It exists for backward
#'   compatibility with structures parsed by older versions that did not write the companion file.
#' @return If \code{type='distances'}: a wide data.frame (\code{RP_proximity_df}) equivalent to that
#'   from \code{ARF_parse_PDB_ribosome()}, with coordinates lifted over to the target organism. Also
#'   writes two CSV files analogous to those from \code{ARF_parse_PDB_ribosome()}. If
#'   \code{type='positionset'}: a named list of target rRNA position vectors (character, formatted as
#'   \code{rRNA_resno}).
#' @seealso \code{\link{ARF_parse_PDB_ribosome}}, \code{\link{dripARF_get_RP_proximity_sets}}
#' @keywords 3D rRNA coordinates conversion liftover
#' @export
#' @examples
#' \dontrun{
#' ARF_convert_Ribo3D_pos("Ribosome.3D.4V6X.ARF.minimum_distances.csv", "4V6X.rRNAs.fasta", "dm",
#'   "drosophila_rRNAs.fa", rRNA_pairs=list(c("rRNA_28S","dm_rRNA_28S"),
#'   c("rRNA_18S","dm_rRNA_18S"), c("rRNA_5.8S","dm_rRNA_5.8S"), c("rRNA_5S","dm_rRNA_5S")))
#' }
ARF_convert_Ribo3D_pos <- function(source_distance_file, source_rRNAs_fasta,
                                   target_species, target_rRNAs_fasta, rRNA_pairs = NULL,
                                   source_positions = NULL, source_sets = NULL, type = "distances",
                                   source_cif_file = NULL) {
  # dplyr hack for %>%
  `%>%` <- magrittr::`%>%`
  
  source_rRNAs <- Biostrings::readBStringSet(file = source_rRNAs_fasta,use.names = T)
  target_rRNAs <- Biostrings::readBStringSet(file = target_rRNAs_fasta,use.names = T)
  names(source_rRNAs) <- sapply(sapply(names(source_rRNAs),strsplit,split=" ",fixed=T),"[",1)
  names(target_rRNAs) <- sapply(sapply(names(target_rRNAs),strsplit,split=" ",fixed=T),"[",1)
  source_rRNAs <- Biostrings::BStringSet(chartr("TtXx", "UuNn", as.character(source_rRNAs)))
  target_rRNAs <- Biostrings::BStringSet(chartr("TtXx", "UuNn", as.character(target_rRNAs)))

  # Auto-detect pairs when not supplied
  if (is.null(rRNA_pairs)) {
      rRNA_pairs <- auto_pair_rRNAs(source_rRNAs_fasta, target_rRNAs_fasta)
  } else {
      # Add same-name sequences not already covered by the supplied pairs
      for (rRNA in names(target_rRNAs)) {
          if ((!rRNA %in% unlist(rRNA_pairs)) && (rRNA %in% names(source_rRNAs)))
              rRNA_pairs <- append(rRNA_pairs, list(c(rRNA, rRNA)))
      }
  }
  rRNA_s2t <- sapply(rRNA_pairs,"[",2)
  names(rRNA_s2t) <- sapply(rRNA_pairs,"[",1)
  
  # list of transformation vectors
  s_2_t <- list()
  for (pair in rRNA_pairs) {
    rRNAs <- source_rRNAs[pair[1]]
    seqs_to_align <- append(rRNAs, target_rRNAs[pair[2]])
    seqs_to_align <- Biostrings::BStringSet(gsub("[^ACGUTacgutRYSWKMBDHVNryswkmbdhvn-]", "N",
                                                 as.character(seqs_to_align)))
    alignment <- strsplit(as.character(msa::msaClustalW(Biostrings::RNAStringSet(seqs_to_align))@unmasked),
                          split="")
    # Read the alignment into S2T vector 
    s_2_t[[pair[1]]] <- rep(NA,length(alignment[[1]])) 
    spos <- 0
    tpos <- 0
    for (i in 1:length(alignment[[1]])){
      if (alignment[[2]][i]!="-") {tpos=tpos+1}
      if (alignment[[1]][i]!="-") {
        spos = spos+1
        if (alignment[[2]][i]!="-") {s_2_t[[pair[1]]][spos] <- tpos }
      }
    }
  }

  # Build auth_resno → FASTA-position maps so the alignment vector is indexed correctly.
  # Priority: companion rRNA_resno_map.csv written by ARF_parse_PDB_ribosome (auto-detected
  # from the distance file path), then source_cif_file as a fallback for structures parsed
  # with an older version of ARF that did not write the companion file.
  auth_to_fasta_pos <- list()

  resno_map_file <- sub("minimum_distances\\.csv$", "rRNA_resno_map.csv", source_distance_file)
  if (file.exists(resno_map_file)) {
    resno_map_df <- utils::read.csv(resno_map_file, stringsAsFactors = FALSE)
    for (rna in unique(resno_map_df$RNA_molecule)) {
      sub_map <- resno_map_df[resno_map_df$RNA_molecule == rna, ]
      auth_to_fasta_pos[[rna]] <- stats::setNames(sub_map$fasta_pos,
                                                   as.character(sub_map$auth_resno))
    }
  } else if (!is.null(source_cif_file) && file.exists(source_cif_file)) {
    cif_lines <- readLines(source_cif_file, warn = FALSE)
    hdr_idx   <- grep("^_pdbx_poly_seq_scheme\\.", cif_lines)
    if (length(hdr_idx) > 0) {
      col_names  <- trimws(sub("^_pdbx_poly_seq_scheme\\.", "", cif_lines[hdr_idx]))
      seq_id_col <- which(col_names == "seq_id")
      auth_col   <- which(col_names == "auth_seq_num")
      strand_col <- which(col_names == "pdb_strand_id")
      data_start <- max(hdr_idx) + 1L
      data_lines <- cif_lines[data_start:length(cif_lines)]
      end_at <- grep("^#|^loop_|^_", data_lines)
      if (length(end_at)) data_lines <- data_lines[seq_len(min(end_at) - 1L)]
      data_lines <- data_lines[nzchar(trimws(data_lines))]
      chain_maps <- list()
      for (ln in data_lines) {
        p     <- strsplit(trimws(ln), "\\s+")[[1]]
        if (length(p) < max(seq_id_col, auth_col, strand_col)) next
        auth_v <- suppressWarnings(as.integer(p[auth_col]))
        seq_v  <- suppressWarnings(as.integer(p[seq_id_col]))
        if (is.na(auth_v) || is.na(seq_v)) next
        chain  <- p[strand_col]
        if (is.null(chain_maps[[chain]])) chain_maps[[chain]] <- list()
        chain_maps[[chain]][[as.character(auth_v)]] <- seq_v
      }
      for (rna_name in names(source_rRNAs)) {
        fasta_len <- Biostrings::width(source_rRNAs[rna_name])
        matching  <- names(chain_maps)[sapply(chain_maps, length) == fasta_len]
        if (length(matching) == 1L)
          auth_to_fasta_pos[[rna_name]] <- chain_maps[[matching]]
      }
    }
  }

  # Create the target distance data frame by liftovering the source below
  source_distance_df <- read.csv2(source_distance_file,header = TRUE,sep = ",",stringsAsFactors = FALSE)
  target_distance_df <- NULL

  for (pair in rRNA_pairs) {
    source_temp_df <- source_distance_df%>%dplyr::filter(RNA_molecule==pair[1])%>%dplyr::mutate(distance=as.numeric(distance))
    if (nrow(source_temp_df) == 0L) {
      message("  Skipping pair (", pair[1], " -> ", pair[2],
              "): no rows in distance CSV for this rRNA.")
      next
    }
    source_residues <- unique(source_temp_df$RNA_residue)

    # Convert auth residue numbers to FASTA sequential positions if mapping available
    a2f <- auth_to_fasta_pos[[pair[1]]]
    if (!is.null(a2f)) {
      fasta_pos     <- as.integer(a2f[as.character(source_residues)])
      target_residues <- s_2_t[[pair[1]]][fasta_pos]
    } else {
      target_residues <- s_2_t[[pair[1]]][source_residues]
    }

    # take all source positions and transform using s2t vector
    if (!is.null(a2f)) {
      target_temp_df <- source_temp_df%>%dplyr::filter(RNA_residue%in%source_residues[!is.na(target_residues)])%>%
        dplyr::mutate(RNA_residue=s_2_t[[pair[1]]][as.integer(a2f[as.character(RNA_residue)])], RNA_molecule=pair[2])
    } else {
      target_temp_df <- source_temp_df%>%dplyr::filter(RNA_residue%in%source_residues[!is.na(target_residues)])%>%
        dplyr::mutate(RNA_residue=s_2_t[[pair[1]]][RNA_residue], RNA_molecule=pair[2])
    }
    
    # find source noVal intervals
    vec <- which(!(1:max(source_temp_df$RNA_residue))%in%source_temp_df$RNA_residue)  
    x <- replace(NA, vec, vec)
    l <- split(x, with(rle(is.na(x)), rep(seq.int(length(lengths)), lengths)))
    source_noVal_intervals <- Filter(Negate(anyNA), l)
    
    # find target noVal intervals
    vec <- which(!(1:max(target_temp_df$RNA_residue))%in%target_temp_df$RNA_residue)
    x <- replace(NA, vec, vec)
    l <- split(x, with(rle(is.na(x)), rep(seq.int(length(lengths)), lengths)))
    target_noVal_intervals <- Filter(Negate(anyNA), l)
    
    rm(x,l,vec)
    lengths(source_noVal_intervals)
    lengths(target_noVal_intervals[lengths(target_noVal_intervals)>=5])
    
    # For each target noVal interval less than 5, create values with linear change
    for (noVal_interval in target_noVal_intervals[lengths(target_noVal_intervals)<5]){
      min_temp_df <- target_temp_df%>%dplyr::filter(RNA_residue==min(noVal_interval)-1)%>%
        dplyr::arrange(RP)
      max_temp_df <- target_temp_df%>%dplyr::filter(RNA_residue==max(noVal_interval)+1)%>%
        dplyr::arrange(RP)
      step <- (max_temp_df$distance - min_temp_df$distance) / length(noVal_interval+1)
      for (i in 1:length(noVal_interval+1)){
        temp_df <- min_temp_df%>%dplyr::mutate(RNA_residue=RNA_residue+i)
        temp_df$distance <- temp_df$distance + (i*step)
        target_temp_df <- rbind(target_temp_df, temp_df)
      }
    }
    target_distance_df <- rbind(target_distance_df, target_temp_df)
  }
  target_distance_df <- target_distance_df%>%dplyr::arrange(RP,RNA_molecule,RNA_residue)
  
  readr::write_csv(target_distance_df, paste(gsub(pattern = ".csv$",replacement = "",source_distance_file),
                                               target_species,"converted.csv",sep="."))
  
  RP_proximity_df <- reshape2::dcast(target_distance_df, RNA_molecule+RNA_residue~RP, 
                                     value.var="distance",fun.aggregate = min)
  colnames(RP_proximity_df)[1:2] <- c("rRNA","resno")
  RP_proximity_df[RP_proximity_df == -Inf] <- NA
  RP_proximity_df[RP_proximity_df == Inf] <- NA
  rownames(RP_proximity_df) = paste(RP_proximity_df$rRNA, RP_proximity_df$resno, sep = "_")
  
  readr::write_csv(RP_proximity_df,paste(gsub(pattern = ".ARF.minimum_distances.csv$",
                                                replacement = ".ARF.minDist_matrix",source_distance_file),
                                           target_species,"converted.csv",sep="."))
  
  if (type=="distances") { 
    return(RP_proximity_df)
  } else if(type%in%c("positionset")) { #,"collisionsets")) {
    # Difference in collisionsets is it does not liftover the random sets, instead it creates them after liftovering and add them in,
    # It also returns a data.frame for gsea_sets
    
    target_positions <- list()
    # if (type=="collisionsets") {
    #   source_positions <- sapply(unique(source_sets$ont[!grepl(pattern = "Rand[0-9]*_",source_sets$ont)]),
    #                              function(x)(return(source_sets$gene[source_sets$ont==x]))) 
    # }
    
    for (setid in names(source_positions)){
      posset <- source_positions[[setid]]
      target_positions[[setid]] <- c()
      
      rRNAs_in_set <- sapply(strsplit(posset,split = "_[0-9]*$"),"[[",1)
      pos_in_set <- unname(sapply(posset, FUN=function(x){l <- strsplit(x, split = "_",fixed = T)[[1]]; return(as.numeric(l[length(l)]))}))

      for(rRNA in unique(rRNAs_in_set)){
        source_residues <- pos_in_set[rRNAs_in_set==rRNA]
        target_residues <- s_2_t[[rRNA]][source_residues]
        target_residues <- target_residues[!is.na(target_residues)]
        if (length(target_residues)>0){
          target_positions[[setid]] <- append(target_positions[[setid]], paste(rRNA_s2t[rRNA],target_residues,sep = "_"))
        }
      }
    }
    
    # if (type=="collisionsets") {
    #   # borrowed from dripARF_get_RP_proximity_sets for adding the random sets
    #   gsea_sets_RP <- do.call("rbind", lapply(names(target_positions), FUN = function(RP){
    #     tmp_df<-NULL
    #     proxpos <- target_positions[[RP]]
    #     
    #     tmp_df <- data.frame(ont=RP,gene=paste(RP_proximity_df$rRNA[proxpos], RP_proximity_df$resno[proxpos], sep = "_"))
    #     rands <- c((1:100)*(round(dim(RP_proximity_df)[1]/100,digits = 0)-1))
    #     
    #     tmp_df <- rbind(tmp_df, as.data.frame(do.call("rbind", lapply(1:99, FUN = function(i){
    #       randset <- ((proxpos+rands[i]) %% (dim(RP_proximity_df)[1]))+1
    #       return(data.frame(ont=paste(paste("Rand",as.character(i),sep = ""),RP,sep="_"),
    #                         gene=paste(RP_proximity_df$rRNA[randset], RP_proximity_df$resno[randset], sep = "_")))
    #     }))))
    #     return(tmp_df)
    #   }))
    #   return(gsea_sets_RP) # type is collisionsets
    # } 
    return(target_positions) # type is still positionset
  }
  return(NULL) # type is invalid
}

