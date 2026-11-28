#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(digest)
    library(ggplot2)
    library(grid)
    library(jsonlite)
})

project_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
required_marker <- file.path(
    project_root,
    "analysis",
    "00_setup",
    "analysis_lock_v1.md"
)
if (!file.exists(required_marker)) {
    stop("Run the Week 20 analysis from the RSA_GDM_project root.")
}

table_dir <- file.path(project_root, "results", "tables")
figure_dir <- file.path(project_root, "figures")
log_dir <- file.path(project_root, "results", "logs", "week20")
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

read_csv_utf8 <- function(path) {
    lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
    if (length(lines) > 0L) {
        lines[[1L]] <- sub("^\ufeff", "", lines[[1L]])
    }
    utils::read.csv(
        text = paste(lines, collapse = "\n"),
        check.names = FALSE,
        stringsAsFactors = FALSE,
        quote = "\""
    )
}

write_csv <- function(data, path) {
    utils::write.csv(
        data,
        file = path,
        row.names = FALSE,
        quote = TRUE,
        na = ""
    )
}

sha256_file <- function(path) {
    toupper(digest::digest(
        file = path,
        algo = "sha256",
        serialize = FALSE
    ))
}

manifest_hash <- function(manifest, key_column, key_value) {
    rows <- manifest[manifest[[key_column]] == key_value, , drop = FALSE]
    if (nrow(rows) != 1L) {
        return(NA_character_)
    }
    toupper(as.character(rows$sha256[[1L]]))
}

normalize_direction <- function(value, axis) {
    token <- tolower(trimws(as.character(value)))
    suffix <- tolower(axis)
    if (identical(token, paste0("activated_in_", suffix))) {
        return("activated")
    }
    if (identical(token, paste0("suppressed_in_", suffix))) {
        return("suppressed")
    }
    NA_character_
}

make_inventory <- function(data, axis, feature_column) {
    feature_id <- toupper(trimws(as.character(data[[feature_column]])))
    collection <- trimws(as.character(data$collection))
    normalized_direction <- vapply(
        data$direction,
        normalize_direction,
        character(1),
        axis = axis
    )
    canonical_key <- paste(feature_id, collection, sep = "|")
    data.frame(
        record_id = paste(axis, seq_len(nrow(data)), sep = "_"),
        axis = axis,
        feature_id = feature_id,
        collection = collection,
        canonical_key = canonical_key,
        frozen_direction = as.character(data$direction),
        normalized_direction = normalized_direction,
        frozen_effect_or_NES = suppressWarnings(as.numeric(data$NES)),
        frozen_significance = suppressWarnings(as.numeric(data$padj)),
        lock_id = as.character(data$lock_id),
        evidence_boundary = NA_character_,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}

input_specs <- data.frame(
    path = c(
        "results/tables/lock_v1/rpl_candidate_pathways.csv",
        "results/tables/lock_v1/gdm_candidate_pathways.csv",
        "results/tables/week12_program_evidence.csv",
        "results/tables/week15_gdm_pathway_summary.csv",
        "results/tables/week19_candidate_axis_evidence.csv",
        "results/tables/week19_multimodal_evidence_matrix.csv"
    ),
    evidence_role = c(
        "RPL frozen exploratory program inventory",
        "GDM frozen exploratory program inventory",
        "frozen disease program external-direction labels",
        "GDM exploratory single-cell program positioning",
        "Week 19 disease-axis evidence boundary",
        "Week 19 multimodal evidence boundary"
    ),
    expected_rows = c(42L, 38L, 80L, 38L, 3L, 15L),
    manifest_role = c(
        "week9_lock_table_manifest",
        "week9_lock_table_manifest",
        "week12_signature_manifest",
        "week15_signature_manifest",
        "week19_signature_manifest",
        "week19_signature_manifest"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)

missing_inputs <- input_specs$path[!file.exists(input_specs$path)]
if (length(missing_inputs) > 0L) {
    stop(
        "Week 20 frozen inputs are missing: ",
        paste(missing_inputs, collapse = ", ")
    )
}

lock_manifest <- read_csv_utf8(
    "results/tables/lock_v1/lock_v1_table_manifest.csv"
)
week12_manifest <- read_csv_utf8(
    "results/tables/week12_signature_manifest.csv"
)
week15_manifest <- read_csv_utf8(
    "results/tables/week15_signature_manifest.csv"
)
week19_manifest <- read_csv_utf8(
    "results/tables/week19_signature_manifest.csv"
)

manifest_rows <- list(
    week9_lock_table_manifest = lock_manifest,
    week12_signature_manifest = week12_manifest,
    week15_signature_manifest = week15_manifest,
    week19_signature_manifest = week19_manifest
)

input_integrity <- input_specs
input_integrity$observed_rows <- vapply(
    input_integrity$path,
    function(path) nrow(read_csv_utf8(path)),
    integer(1)
)
input_integrity$bytes <- as.numeric(file.info(input_integrity$path)$size)
input_integrity$sha256 <- vapply(
    input_integrity$path,
    sha256_file,
    character(1)
)
input_integrity$signed_sha256 <- vapply(
    seq_len(nrow(input_integrity)),
    function(index) {
        role <- input_integrity$manifest_role[[index]]
        manifest <- manifest_rows[[role]]
        if (role == "week9_lock_table_manifest") {
            manifest_hash(
                manifest,
                "artifact",
                basename(input_integrity$path[[index]])
            )
        } else {
            manifest_hash(
                manifest,
                "path",
                input_integrity$path[[index]]
            )
        }
    },
    character(1)
)
input_integrity$hash_match <- !is.na(input_integrity$signed_sha256) &
    input_integrity$sha256 == input_integrity$signed_sha256
input_integrity$status <- ifelse(
    input_integrity$bytes > 0 &
        input_integrity$observed_rows == input_integrity$expected_rows &
        input_integrity$hash_match,
    "pass",
    "fail"
)
write_csv(
    input_integrity[, c(
        "path",
        "evidence_role",
        "expected_rows",
        "observed_rows",
        "bytes",
        "sha256",
        "manifest_role",
        "signed_sha256",
        "hash_match",
        "status"
    )],
    file.path(table_dir, "week20_input_integrity_audit.csv")
)

provenance_path <- "docs/snapshots/week19_signed_live_documents.provenance.csv"
if (!file.exists(provenance_path)) {
    stop("Week 19 signed live-document provenance is missing.")
}
week19_provenance <- read_csv_utf8(provenance_path)
required_provenance_columns <- c(
    "path",
    "source_commit",
    "signed_manifest_path",
    "signed_bytes",
    "signed_sha256",
    "snapshot_path",
    "snapshot_rule"
)
if (!all(required_provenance_columns %in% names(week19_provenance))) {
    stop("Week 19 snapshot provenance has an unexpected schema.")
}
if (nrow(week19_provenance) != 2L) {
    stop("Expected two Week 19 signed live-document snapshots.")
}

week19_snapshot_audit <- lapply(
    seq_len(nrow(week19_manifest)),
    function(index) {
        signed_path <- week19_manifest$path[[index]]
        provenance_index <- match(signed_path, week19_provenance$path)
        snapshot_substitution <- !is.na(provenance_index)
        if (snapshot_substitution) {
            audit_path <- week19_provenance$snapshot_path[[provenance_index]]
            audit_mode <- "snapshot_substitution"
        } else {
            audit_path <- signed_path
            audit_mode <- "direct_live_artifact"
        }
        actual_bytes <- as.numeric(file.info(audit_path)$size)
        actual_sha256 <- sha256_file(audit_path)
        expected_bytes <- as.numeric(week19_manifest$bytes[[index]])
        expected_sha256 <- toupper(week19_manifest$sha256[[index]])
        provenance_pass <- TRUE
        provenance_state <- "not_applicable"
        if (snapshot_substitution) {
            provenance_state <- if (provenance_pass) "pass" else "fail"
            provenance_pass <- as.numeric(
                week19_provenance$signed_bytes[[provenance_index]]
            ) == expected_bytes &
                toupper(
                    week19_provenance$signed_sha256[[provenance_index]]
                ) == expected_sha256
            provenance_state <- if (provenance_pass) "pass" else "fail"
        }
        data.frame(
            signed_path = signed_path,
            audit_path = audit_path,
            audit_mode = audit_mode,
            source_commit = if (snapshot_substitution) {
                week19_provenance$source_commit[[provenance_index]]
            } else {
                ""
            },
            expected_bytes = expected_bytes,
            actual_bytes = actual_bytes,
            expected_sha256 = expected_sha256,
            actual_sha256 = actual_sha256,
            provenance_status = provenance_state,
            status = if (
                provenance_pass &
                    actual_bytes == expected_bytes &
                    actual_sha256 == expected_sha256
            ) {
                "pass"
            } else {
                "fail"
            },
            stringsAsFactors = FALSE,
            check.names = FALSE
        )
    }
)
week19_snapshot_audit <- do.call(rbind, week19_snapshot_audit)
write_csv(
    week19_snapshot_audit,
    file.path(table_dir, "week20_week19_signature_snapshot_audit.csv")
)

rpl_programs <- read_csv_utf8(
    "results/tables/lock_v1/rpl_candidate_pathways.csv"
)
gdm_programs <- read_csv_utf8(
    "results/tables/lock_v1/gdm_candidate_pathways.csv"
)
program_evidence <- read_csv_utf8(
    "results/tables/week12_program_evidence.csv"
)
gdm_pathway <- read_csv_utf8(
    "results/tables/week15_gdm_pathway_summary.csv"
)
candidate_axis <- read_csv_utf8(
    "results/tables/week19_candidate_axis_evidence.csv"
)
multimodal_evidence <- read_csv_utf8(
    "results/tables/week19_multimodal_evidence_matrix.csv"
)

if (nrow(rpl_programs) != 42L) {
    stop("Expected 42 frozen RPL programs.")
}
if (nrow(gdm_programs) != 38L) {
    stop("Expected 38 frozen GDM programs.")
}
if (nrow(program_evidence) != 80L) {
    stop("Expected 80 frozen program evidence rows.")
}

rpl_inventory <- make_inventory(rpl_programs, "RPL", "pathway")
gdm_inventory <- make_inventory(gdm_programs, "GDM", "pathway")
inventory <- rbind(rpl_inventory, gdm_inventory)

evidence_key <- paste(
    program_evidence$axis,
    toupper(trimws(program_evidence$feature_id)),
    trimws(program_evidence$collection),
    sep = "|"
)
inventory$evidence_lookup_key <- paste(
    inventory$axis,
    inventory$feature_id,
    inventory$collection,
    sep = "|"
)
evidence_index <- match(inventory$evidence_lookup_key, evidence_key)
inventory$external_direction_supported <- ifelse(
    is.na(evidence_index),
    NA,
    toupper(as.character(
        program_evidence$direction_supported[evidence_index]
    ))
)
inventory$external_evidence_label <- ifelse(
    is.na(evidence_index),
    NA_character_,
    as.character(program_evidence$evidence_label[evidence_index])
)
inventory$independent_external_cohorts <- ifelse(
    is.na(evidence_index),
    NA,
    as.numeric(
        program_evidence$independent_external_cohorts[evidence_index]
    )
)
inventory$evidence_boundary <-
    "descriptive_program_overlap_only_pending_week21"

invalid_directions <- sum(is.na(inventory$normalized_direction))
invalid_evidence_links <- sum(is.na(evidence_index))
invalid_direction_effect <- sum(
    (
        inventory$normalized_direction == "activated" &
            inventory$frozen_effect_or_NES <= 0
    ) |
        (
            inventory$normalized_direction == "suppressed" &
                inventory$frozen_effect_or_NES >= 0
        ),
    na.rm = TRUE
)
invalid_significance <- sum(
    is.na(inventory$frozen_significance) |
        inventory$frozen_significance <= 0 |
        inventory$frozen_significance > 1
)

write_csv(
    inventory[, c(
        "record_id",
        "axis",
        "feature_id",
        "collection",
        "canonical_key",
        "frozen_direction",
        "normalized_direction",
        "frozen_effect_or_NES",
        "frozen_significance",
        "external_direction_supported",
        "external_evidence_label",
        "independent_external_cohorts",
        "lock_id",
        "evidence_boundary"
    )],
    file.path(table_dir, "week20_frozen_program_inventory.csv")
)

collection_order <- c("Hallmark", "KEGG_legacy", "GO_BP")
observed_collections <- unique(inventory$collection)
collection_order <- c(
    collection_order[collection_order %in% observed_collections],
    sort(setdiff(observed_collections, collection_order))
)
inventory$collection <- factor(
    inventory$collection,
    levels = collection_order
)

rpl_rows <- inventory[inventory$axis == "RPL", , drop = FALSE]
gdm_rows <- inventory[inventory$axis == "GDM", , drop = FALSE]
shared_keys <- sort(intersect(
    rpl_rows$canonical_key,
    gdm_rows$canonical_key
))

shared_table <- lapply(shared_keys, function(key) {
    rpl_row <- rpl_rows[rpl_rows$canonical_key == key, , drop = FALSE]
    gdm_row <- gdm_rows[gdm_rows$canonical_key == key, , drop = FALSE]
    direction_class <- if (
        rpl_row$normalized_direction[[1L]] ==
            gdm_row$normalized_direction[[1L]]
    ) {
        "same_direction"
    } else {
        "opposite_direction"
    }
    data.frame(
        canonical_key = key,
        feature_id = rpl_row$feature_id[[1L]],
        collection = as.character(rpl_row$collection[[1L]]),
        rpl_frozen_direction = rpl_row$frozen_direction[[1L]],
        gdm_frozen_direction = gdm_row$frozen_direction[[1L]],
        rpl_normalized_direction = rpl_row$normalized_direction[[1L]],
        gdm_normalized_direction = gdm_row$normalized_direction[[1L]],
        direction_class = direction_class,
        rpl_frozen_effect_or_NES = rpl_row$frozen_effect_or_NES[[1L]],
        gdm_frozen_effect_or_NES = gdm_row$frozen_effect_or_NES[[1L]],
        rpl_frozen_significance = rpl_row$frozen_significance[[1L]],
        gdm_frozen_significance = gdm_row$frozen_significance[[1L]],
        rpl_external_direction_supported =
            rpl_row$external_direction_supported[[1L]],
        gdm_external_direction_supported =
            gdm_row$external_direction_supported[[1L]],
        rpl_external_evidence_label =
            rpl_row$external_evidence_label[[1L]],
        gdm_external_evidence_label =
            gdm_row$external_evidence_label[[1L]],
        shared_axis_status =
            "descriptive_program_overlap_only_pending_week21",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
})

if (length(shared_table) == 0L) {
    shared_table <- data.frame(
        canonical_key = character(),
        feature_id = character(),
        collection = character(),
        rpl_frozen_direction = character(),
        gdm_frozen_direction = character(),
        rpl_normalized_direction = character(),
        gdm_normalized_direction = character(),
        direction_class = character(),
        rpl_frozen_effect_or_NES = numeric(),
        gdm_frozen_effect_or_NES = numeric(),
        rpl_frozen_significance = numeric(),
        gdm_frozen_significance = numeric(),
        rpl_external_direction_supported = character(),
        gdm_external_direction_supported = character(),
        rpl_external_evidence_label = character(),
        gdm_external_evidence_label = character(),
        shared_axis_status = character(),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
} else {
    shared_table <- do.call(rbind, shared_table)
}
write_csv(
    shared_table,
    file.path(table_dir, "week20_shared_program_table.csv")
)

same_direction_shared <- sum(
    shared_table$direction_class == "same_direction"
)
opposite_direction_shared <- sum(
    shared_table$direction_class == "opposite_direction"
)

all_keys <- sort(unique(inventory$canonical_key))
overlap_audit <- lapply(all_keys, function(key) {
    key_rows <- inventory[inventory$canonical_key == key, , drop = FALSE]
    in_rpl <- any(key_rows$axis == "RPL")
    in_gdm <- any(key_rows$axis == "GDM")
    if (in_rpl && in_gdm) {
        rpl_direction <- key_rows$normalized_direction[
            key_rows$axis == "RPL"
        ][[1L]]
        gdm_direction <- key_rows$normalized_direction[
            key_rows$axis == "GDM"
        ][[1L]]
        overlap_class <- if (rpl_direction == gdm_direction) {
            "shared_same_direction"
        } else {
            "shared_opposite_direction"
        }
    } else if (in_rpl) {
        overlap_class <- "RPL_only"
    } else {
        overlap_class <- "GDM_only"
    }
    data.frame(
        canonical_key = key,
        feature_id = key_rows$feature_id[[1L]],
        collection = as.character(key_rows$collection[[1L]]),
        in_rpl = in_rpl,
        in_gdm = in_gdm,
        rpl_normalized_direction = if (in_rpl) {
            key_rows$normalized_direction[key_rows$axis == "RPL"][[1L]]
        } else {
            NA_character_
        },
        gdm_normalized_direction = if (in_gdm) {
            key_rows$normalized_direction[key_rows$axis == "GDM"][[1L]]
        } else {
            NA_character_
        },
        overlap_class = overlap_class,
        evidence_boundary =
            "descriptive_program_overlap_only_pending_week21",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
})
overlap_audit <- do.call(rbind, overlap_audit)
write_csv(
    overlap_audit,
    file.path(table_dir, "week20_program_overlap_audit.csv")
)

collection_summary <- lapply(collection_order, function(collection) {
    collection_rows <- inventory[
        inventory$collection == collection,
        ,
        drop = FALSE
    ]
    rpl_collection <- collection_rows[
        collection_rows$axis == "RPL",
        ,
        drop = FALSE
    ]
    gdm_collection <- collection_rows[
        collection_rows$axis == "GDM",
        ,
        drop = FALSE
    ]
    shared <- sort(intersect(
        rpl_collection$canonical_key,
        gdm_collection$canonical_key
    ))
    shared_rows <- shared_table[
        shared_table$collection == collection,
        ,
        drop = FALSE
    ]
    rpl_count <- nrow(rpl_collection)
    gdm_count <- nrow(gdm_collection)
    shared_count <- length(shared)
    smaller_count <- min(c(rpl_count, gdm_count))
    data.frame(
        collection = collection,
        rpl_programs = rpl_count,
        gdm_programs = gdm_count,
        exact_shared_programs = shared_count,
        same_direction_shared = sum(
            shared_rows$direction_class == "same_direction"
        ),
        opposite_direction_shared = sum(
            shared_rows$direction_class == "opposite_direction"
        ),
        rpl_only = length(setdiff(
            rpl_collection$canonical_key,
            gdm_collection$canonical_key
        )),
        gdm_only = length(setdiff(
            gdm_collection$canonical_key,
            rpl_collection$canonical_key
        )),
        shared_fraction_of_smaller_disease_set = if (
            smaller_count > 0
        ) {
            shared_count / smaller_count
        } else {
            NA_real_
        },
        evidence_boundary =
            "descriptive_program_overlap_only_pending_week21",
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
})
collection_summary <- do.call(rbind, collection_summary)
write_csv(
    collection_summary,
    file.path(table_dir, "week20_collection_overlap_summary.csv")
)

category_levels <- c(
    "RPL_only",
    "shared_same_direction",
    "shared_opposite_direction",
    "GDM_only"
)
count_rows <- do.call(rbind, lapply(collection_order, function(collection) {
    rows <- overlap_audit[
        overlap_audit$collection == collection,
        ,
        drop = FALSE
    ]
    data.frame(
        collection = collection,
        category = category_levels,
        programs = c(
            sum(rows$overlap_class == "RPL_only"),
            sum(rows$overlap_class == "shared_same_direction"),
            sum(rows$overlap_class == "shared_opposite_direction"),
            sum(rows$overlap_class == "GDM_only")
        ),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
}))
count_rows$collection <- factor(
    count_rows$collection,
    levels = rev(collection_order)
)
count_rows$category <- factor(
    count_rows$category,
    levels = category_levels
)

bar_plot <- ggplot(
    count_rows,
    aes(x = collection, y = programs, fill = category)
) +
    geom_col(width = 0.66, color = "white", linewidth = 0.3) +
    coord_flip() +
    scale_fill_manual(
        values = c(
            RPL_only = "#7895A8",
            shared_same_direction = "#287A72",
            shared_opposite_direction = "#B46A3C",
            GDM_only = "#C2A77B"
        ),
        drop = FALSE
    ) +
    labs(
        title = "Frozen program inventory and exact-key overlap",
        subtitle = "Exact feature_id + collection only; descriptive counts",
        x = NULL,
        y = "Frozen programs",
        fill = NULL
    ) +
    theme_minimal(base_family = "sans", base_size = 11) +
    theme(
        panel.grid.major.y = element_blank(),
        legend.position = "top",
        plot.title = element_text(face = "bold")
    )

if (nrow(shared_table) > 0L) {
    shared_plot_data <- do.call(rbind, lapply(
        seq_len(nrow(shared_table)),
        function(index) {
            data.frame(
                program = shared_table$feature_id[[index]],
                collection = shared_table$collection[[index]],
                direction_class = shared_table$direction_class[[index]],
                axis = c("RPL", "GDM"),
                NES = c(
                    shared_table$rpl_frozen_effect_or_NES[[index]],
                    shared_table$gdm_frozen_effect_or_NES[[index]]
                ),
                stringsAsFactors = FALSE,
                check.names = FALSE
            )
        }
    ))
    shared_plot_data$program_label <- vapply(
        shared_plot_data$program,
        function(value) paste(strwrap(value, width = 34), collapse = "\n"),
        character(1)
    )
    shared_plot <- ggplot(
        shared_plot_data,
        aes(x = axis, y = NES, group = program)
    ) +
        geom_hline(yintercept = 0, color = "#8B8B8B", linewidth = 0.35) +
        geom_line(color = "#B9B9B9", linewidth = 0.8) +
        geom_point(
            aes(fill = direction_class),
            shape = 21,
            size = 4,
            color = "#2D2D2D",
            stroke = 0.5
        ) +
        facet_wrap(
            ~ program_label,
            ncol = 1,
            scales = "free_y"
        ) +
        scale_fill_manual(
            values = c(
                same_direction = "#287A72",
                opposite_direction = "#B46A3C"
            )
        ) +
        labs(
            title = "Exact shared programs",
            subtitle = "Frozen NES shown without re-testing or cross-disease pooling",
            x = NULL,
            y = "Frozen NES",
            fill = NULL
        ) +
        theme_minimal(base_family = "sans", base_size = 10) +
        theme(
            strip.text = element_text(face = "bold", size = 8),
            legend.position = "top",
            plot.title = element_text(face = "bold")
        )
} else {
    shared_plot <- ggplot() +
        annotate(
            "text",
            x = 0,
            y = 0,
            label = "No exact feature_id + collection overlap",
            size = 5,
            color = "#555555"
        ) +
        xlim(-1, 1) +
        ylim(-1, 1) +
        theme_void(base_family = "sans") +
        labs(title = "Exact shared programs: 0")
}

figure_path <- "figures/week20_shared_program_map.png"
grDevices::png(
    filename = figure_path,
    width = 12,
    height = 8,
    units = "in",
    res = 180,
    type = "cairo-png",
    bg = "white"
)
grid.newpage()
pushViewport(viewport(
    layout = grid.layout(
        nrow = 2,
        ncol = 1,
        heights = unit(c(1.0, 1.25), c("null", "null"))
    )
))
print(
    bar_plot,
    vp = viewport(layout.pos.row = 1, layout.pos.col = 1)
)
print(
    shared_plot,
    vp = viewport(layout.pos.row = 2, layout.pos.col = 1)
)
dev.off()

rpl_key_duplicates <- sum(duplicated(rpl_rows$canonical_key))
gdm_key_duplicates <- sum(duplicated(gdm_rows$canonical_key))
manifest_audit_failures <- sum(week19_snapshot_audit$status != "pass")
provenance_audit_failures <- sum(
    week19_snapshot_audit$provenance_status == "fail"
)
snapshot_substitutions <- sum(
    week19_snapshot_audit$audit_mode == "snapshot_substitution"
)
direct_artifacts <- sum(
    week19_snapshot_audit$audit_mode == "direct_live_artifact"
)
input_integrity_failures <- sum(input_integrity$status != "pass")
raw_omics_inputs <- sum(grepl("^data/", input_specs$path))

rpl_collection_counts <- paste(
    vapply(collection_order, function(collection) {
        paste0(
            collection,
            "=",
            sum(
                rpl_rows$collection == collection
            )
        )
    }, character(1)),
    collapse = ";"
)
gdm_collection_counts <- paste(
    vapply(collection_order, function(collection) {
        paste0(
            collection,
            "=",
            sum(
                gdm_rows$collection == collection
            )
        )
    }, character(1)),
    collapse = ";"
)

validation_checks <- c(
    "frozen_inputs_present",
    "input_integrity_failures",
    "raw_omics_matrix_inputs",
    "rpl_program_rows",
    "gdm_program_rows",
    "inventory_rows",
    "rpl_duplicate_exact_keys",
    "gdm_duplicate_exact_keys",
    "invalid_program_directions",
    "direction_effect_sign_mismatches",
    "invalid_frozen_significance",
    "program_evidence_link_failures",
    "rpl_collection_composition",
    "gdm_collection_composition",
    "exact_shared_programs",
    "same_direction_shared",
    "opposite_direction_shared",
    "direction_class_sum_consistent",
    "week19_signature_manifest_entries",
    "week19_snapshot_substitutions",
    "week19_direct_artifact_checks",
    "week19_full_manifest_under_snapshot",
    "week19_provenance_checks",
    "permutation_tests",
    "inferential_p_values",
    "M5_status",
    "shared_axis_status",
    "technical_status"
)

validation_values <- c(
    nrow(input_specs),
    input_integrity_failures,
    raw_omics_inputs,
    nrow(rpl_programs),
    nrow(gdm_programs),
    nrow(inventory),
    rpl_key_duplicates,
    gdm_key_duplicates,
    invalid_directions,
    invalid_direction_effect,
    invalid_significance,
    invalid_evidence_links,
    rpl_collection_counts,
    gdm_collection_counts,
    nrow(shared_table),
    same_direction_shared,
    opposite_direction_shared,
    same_direction_shared + opposite_direction_shared,
    nrow(week19_manifest),
    snapshot_substitutions,
    direct_artifacts,
    sum(week19_snapshot_audit$status == "pass"),
    sum(week19_snapshot_audit$provenance_status == "pass"),
    0,
    0,
    "not_evaluated_week20",
    "descriptive_program_overlap_only_pending_week21",
    "completed_pending_human_review"
)

validation_expected <- c(
    "6",
    "0",
    "0",
    "42",
    "38",
    "80",
    "0",
    "0",
    "0",
    "0",
    "0",
    "0",
    "Hallmark=15;KEGG_legacy=1;GO_BP=26",
    "Hallmark=1;KEGG_legacy=7;GO_BP=30",
    "2",
    "1",
    "1",
    "2",
    "28",
    "2",
    "26",
    "28",
    "2",
    "0",
    "0",
    "not_evaluated_week20",
    "descriptive_program_overlap_only_pending_week21",
    "completed_pending_human_review"
)

if (length(validation_values) != length(validation_expected)) {
    stop("Week 20 validation vectors have different lengths.")
}
validation <- data.frame(
    check = validation_checks,
    value = as.character(validation_values),
    expected = validation_expected,
    status = ifelse(
        as.character(validation_values) == validation_expected,
        "pass",
        "fail"
    ),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    validation,
    file.path(table_dir, "week20_validation.csv")
)

settings <- list(
    week = 20L,
    analysis_date = "2026-11-20",
    scope = "frozen_program_descriptive_overlap",
    exact_key_rule = "uppercase_trim_feature_id + collection",
    disease_axes = c("RPL", "GDM"),
    rpl_programs = nrow(rpl_programs),
    gdm_programs = nrow(gdm_programs),
    exact_shared_programs = nrow(shared_table),
    same_direction_shared = same_direction_shared,
    opposite_direction_shared = opposite_direction_shared,
    input_paths = input_specs$path,
    excluded_analyses = c(
        "raw_matrix_concatenation",
        "gene_set_overlap",
        "permutation_testing",
        "FDR_recalculation",
        "candidate_shared_axis_freeze",
        "M5_judgement",
        "MR",
        "colocalization"
    ),
    shared_axis_status =
        "descriptive_program_overlap_only_pending_week21",
    m5_status = "not_evaluated_week20",
    technical_status = "completed_pending_human_review"
)
write_json(
    settings,
    path = file.path(log_dir, "week20_analysis_settings.json"),
    auto_unbox = TRUE,
    pretty = TRUE
)

if (any(validation$status != "pass")) {
    stop("Week 20 technical validation failed.")
}

manifest_paths <- c(
    "analysis/06_integration/67_week20_program_overlap.R",
    "analysis/06_integration/68_verify_week20_reproducibility.ps1",
    "docs/week20_analysis_plan.md",
    "docs/snapshots/week19_decision_log.md",
    "docs/snapshots/week19_schedule_baseline_30_32w.md",
    "docs/snapshots/week19_signed_live_documents.provenance.csv",
    "results/tables/week20_frozen_program_inventory.csv",
    "results/tables/week20_shared_program_table.csv",
    "results/tables/week20_program_overlap_audit.csv",
    "results/tables/week20_collection_overlap_summary.csv",
    "results/tables/week20_input_integrity_audit.csv",
    "results/tables/week20_week19_signature_snapshot_audit.csv",
    "results/tables/week20_validation.csv",
    "results/logs/week20/week20_analysis_settings.json",
    "figures/week20_shared_program_map.png"
)
missing_manifest_paths <- manifest_paths[!file.exists(manifest_paths)]
if (length(missing_manifest_paths) > 0L) {
    stop(
        "Week 20 run-manifest artifacts are missing: ",
        paste(missing_manifest_paths, collapse = ", ")
    )
}
run_manifest <- data.frame(
    role = c(
        "analysis_code",
        "reproducibility_verifier",
        "analysis_plan",
        "signed_snapshot",
        "signed_snapshot",
        "signed_snapshot",
        rep("result", 7),
        "settings",
        "figure"
    ),
    path = manifest_paths,
    bytes = as.numeric(file.info(manifest_paths)$size),
    sha256 = vapply(manifest_paths, sha256_file, character(1)),
    stringsAsFactors = FALSE,
    check.names = FALSE
)
write_csv(
    run_manifest,
    file.path(table_dir, "week20_run_manifest.csv")
)

cat("Week 20 descriptive program comparison completed\n")
cat("RPL programs: ", nrow(rpl_programs), "\n", sep = "")
cat("GDM programs: ", nrow(gdm_programs), "\n", sep = "")
cat("Exact shared programs: ", nrow(shared_table), "\n", sep = "")
cat("Same direction: ", same_direction_shared, "\n", sep = "")
cat("Opposite direction: ", opposite_direction_shared, "\n", sep = "")
cat("Validation failures: ", sum(validation$status != "pass"), "\n", sep = "")
cat(
    "Shared axis status: ",
    "descriptive_program_overlap_only_pending_week21\n",
    sep = ""
)
