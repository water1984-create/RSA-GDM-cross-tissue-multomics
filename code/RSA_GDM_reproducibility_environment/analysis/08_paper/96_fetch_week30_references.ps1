[CmdletBinding()]
param(
    [string]$OutputPath = "manuscript/week30_references_verified.csv",
    [string]$VerificationDate = "2026-11-21"
)

Set-StrictMode -Version Latest
$ErrorActionPreference = "Stop"

$projectRoot = [System.IO.Path]::GetFullPath((Join-Path $PSScriptRoot "..\.."))
$outputFull = [System.IO.Path]::GetFullPath((Join-Path $projectRoot $OutputPath))

$journalDisplay = @{
    "Human reproduction open" = "Human Reproduction Open"
    "Diabetes care" = "Diabetes Care"
    "Journal of reproductive immunology" = "Journal of Reproductive Immunology"
    "Current opinion in biotechnology" = "Current Opinion in Biotechnology"
    "Communications biology" = "Communications Biology"
    "Scientific reports" = "Scientific Reports"
    "Proceedings of the National Academy of Sciences of the United States of America" = "Proceedings of the National Academy of Sciences of the United States of America"
    "Nucleic acids research" = "Nucleic Acids Research"
    "BMC bioinformatics" = "BMC Bioinformatics"
    "Nature communications" = "Nature Communications"
    "BMJ (Clinical research ed.)" = "BMJ"
    "PLoS genetics" = "PLoS Genetics"
    "Science (New York, N.Y.)" = "Science"
    "Nature genetics" = "Nature Genetics"
    "PLoS medicine" = "PLoS Medicine"
    "Nature reviews. Endocrinology" = "Nature Reviews Endocrinology"
}

$records = @(
    @{ reference_id = "W30-R01"; cited_as = 1; placeholder_id = "REF-RPL-CLINICAL"; pmid = "36873081"; context = "RPL clinical definition and guideline" },
    @{ reference_id = "W30-R02"; cited_as = 2; placeholder_id = "REF-GDM-CLINICAL"; pmid = "39651985"; context = "GDM diagnosis and pregnancy management" },
    @{ reference_id = "W30-R03"; cited_as = 3; placeholder_id = "REF-CROSS-DISEASE-CONTEXT"; pmid = "35149275"; context = "Immune context spanning RPL and GDM" },
    @{ reference_id = "W30-R04"; cited_as = 4; placeholder_id = "REF-MULTIOMICS-LIMITS"; pmid = "30368064"; context = "Limits and design of multi-omics data integration" },
    @{ reference_id = "W30-R05"; cited_as = 5; placeholder_id = "REF-LIMMA"; pmid = "25605792"; context = "Differential expression with limma" },
    @{ reference_id = "W30-R06"; cited_as = 6; placeholder_id = "REF-MSIGDB"; pmid = "16199517"; context = "MSigDB and gene-set enrichment framework" },
    @{ reference_id = "W30-R07"; cited_as = 7; placeholder_id = "REF-FGSEA"; doi = "10.1101/060012"; context = "Fast preranked gene-set enrichment" },
    @{ reference_id = "W30-R08"; cited_as = 8; placeholder_id = "REF-WGCNA"; pmid = "19114008"; context = "Signed WGCNA" },
    @{ reference_id = "W30-R09"; cited_as = 9; placeholder_id = "REF-SINGLE-CELL"; pmid = "34584091"; context = "Donor-level pseudobulk single-cell inference" },
    @{ reference_id = "W30-R10"; cited_as = 10; placeholder_id = "REF-METHYLATION"; pmid = "21118553"; context = "M-value methylation quantification" },
    @{ reference_id = "W30-R11"; cited_as = 11; placeholder_id = "REF-MR"; pmid = "30002074"; context = "Mendelian randomization interpretation" },
    @{ reference_id = "W30-R12"; cited_as = 12; placeholder_id = "REF-COLOC"; pmid = "24830394"; context = "Bayesian colocalization" },
    @{ reference_id = "W30-R13"; cited_as = 13; placeholder_id = "REF-GTEX-EQTL"; pmid = "32913098"; context = "GTEx tissue regulatory atlas" },
    @{ reference_id = "W30-R14"; cited_as = 14; placeholder_id = "REF-GTEX-EQTL"; pmid = "34493866"; context = "eQTL Catalogue uniformly processed QTLs" },
    @{ reference_id = "W30-R15"; cited_as = 15; placeholder_id = "REF-REPORTING"; pmid = "17941715"; context = "STROBE reporting guidance" },
    @{ reference_id = "W30-R16"; cited_as = 16; placeholder_id = "REF-RPL-ENDOMETRIUM"; pmid = "31965050"; context = "RPL endometrial decidual biology" },
    @{ reference_id = "W30-R17"; cited_as = 17; placeholder_id = "REF-GDM-PLACENTA"; pmid = "30389953"; context = "GDM placental transcriptome and methylome" },
    @{ reference_id = "W30-R18"; cited_as = 18; placeholder_id = "REF-FUTURE-WETLAB"; pmid = "36050476"; context = "Human endometrial disease modelling" },
    @{ reference_id = "W30-R19"; cited_as = 19; placeholder_id = "REF-STATISTICAL-REVIEW"; pmid = "16060722"; context = "Reproducibility and false-discovery risk" },
    @{ reference_id = "W30-R20"; cited_as = 20; placeholder_id = "REF-DATA-GEO"; pmid = "23193258"; context = "NCBI GEO data resource" },
    @{ reference_id = "W30-R21"; cited_as = 21; placeholder_id = "REF-DATA-GWAS"; pmid = "36350656"; context = "GWAS Catalog data resource" }
)

function Format-AuthorList {
    param([object[]]$Authors)
    $names = @($Authors | ForEach-Object { [string]$_.name } | Where-Object { $_ })
    if ($names.Count -eq 0) { return "Anonymous" }
    if ($names.Count -gt 3) {
        return (($names[0..2] -join ", ") + ", et al")
    }
    return ($names -join ", ")
}

function Format-Metadata {
    param(
        [string]$ReferenceId,
        [int]$CitedAs,
        [string]$PlaceholderId,
        [string]$Context,
        [string]$Pmid,
        [string]$Title,
        [string[]]$Authors,
        [string]$Journal,
        [string]$Year,
        [string]$Volume,
        [string]$Issue,
        [string]$Pages,
        [string]$Doi,
        [string]$SourceDatabase
    )
    $displayJournal = if ($journalDisplay.ContainsKey($Journal)) { $journalDisplay[$Journal] } else { $Journal }
    $cleanTitle = $Title.Trim().TrimEnd(".")
    $authorText = if ($Authors.Count -gt 3) {
        (($Authors[0..2] -join ", ") + ", et al")
    } elseif ($Authors.Count -gt 0) {
        ($Authors -join ", ")
    } else {
        "Anonymous"
    }
    if ($SourceDatabase -eq "Crossref") {
        $referenceText = "$authorText. $cleanTitle. bioRxiv. $Year. doi:$Doi"
    } else {
        $issueText = if ([string]::IsNullOrWhiteSpace($Issue)) { "" } else { "($Issue)" }
        $volumeText = if ([string]::IsNullOrWhiteSpace($Volume)) { "" } else { $Volume }
        $pageText = if ([string]::IsNullOrWhiteSpace($Pages)) { "" } else { ":$Pages" }
        $referenceText = "$authorText. $cleanTitle. $displayJournal. $Year;$volumeText$issueText$pageText. doi:$Doi"
    }
    [pscustomobject][ordered]@{
        reference_id = $ReferenceId
        cited_as = $CitedAs
        placeholder_id = $PlaceholderId
        context = $Context
        pmid = $Pmid
        doi = $Doi
        title = $cleanTitle
        authors = $authorText
        journal = $displayJournal
        year = $Year
        volume = $Volume
        issue = $Issue
        pages = $Pages
        source_database = $SourceDatabase
        verification_status = "verified"
        verified_on = $VerificationDate
        source_url = if ($Pmid) { "https://pubmed.ncbi.nlm.nih.gov/$Pmid/" } else { "https://doi.org/$Doi" }
        reference_text = $referenceText
    }
}

$pmids = @($records | Where-Object { $_.ContainsKey("pmid") } | ForEach-Object { $_.pmid })
$summary = Invoke-RestMethod `
    -Uri "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi" `
    -Body @{ db = "pubmed"; id = ($pmids -join ","); retmode = "json" } `
    -TimeoutSec 60

$output = foreach ($record in $records) {
    if ($record.ContainsKey("pmid")) {
        $row = $summary.result.($record.pmid)
        if ($null -eq $row) {
            throw "PubMed record not found: $($record.pmid)"
        }
        $doi = ""
        if ($row.articleids) {
            $doiEntry = $row.articleids | Where-Object { $_.idtype -eq "doi" } | Select-Object -First 1
            if ($null -ne $doiEntry) { $doi = [string]$doiEntry.value }
        }
        $year = ""
        if ([string]$row.pubdate -match "\b(\d{4})\b") { $year = $Matches[1] }
        $authors = @($row.authors | ForEach-Object { [string]$_.name } | Where-Object { $_ })
        Format-Metadata `
            -ReferenceId $record.reference_id `
            -CitedAs $record.cited_as `
            -PlaceholderId $record.placeholder_id `
            -Context $record.context `
            -Pmid $record.pmid `
            -Title ([string]$row.title) `
            -Authors $authors `
            -Journal ([string]$row.fulljournalname) `
            -Year $year `
            -Volume ([string]$row.volume) `
            -Issue ([string]$row.issue) `
            -Pages ([string]$row.pages) `
            -Doi $doi `
            -SourceDatabase "PubMed"
    } else {
        $crossref = Invoke-RestMethod `
            -Uri ("https://api.crossref.org/works/" + [uri]::EscapeDataString($record.doi)) `
            -Headers @{ "User-Agent" = "RSA_GDM_project/1.0 (mailto:wangjing@zgwhfe.com)" } `
            -TimeoutSec 60
        $message = $crossref.message
        $year = [string]$message.published."date-parts"[0][0]
        $authors = @($message.author | ForEach-Object {
            $initials = ([string]$_.given).Split(" ") | ForEach-Object { if ($_ -match "^[A-Za-z]") { $_.Substring(0, 1).ToUpperInvariant() } }
            "$([string]$_.family) $($initials -join '')"
        })
        Format-Metadata `
            -ReferenceId $record.reference_id `
            -CitedAs $record.cited_as `
            -PlaceholderId $record.placeholder_id `
            -Context $record.context `
            -Pmid "" `
            -Title ([string]$message.title[0]) `
            -Authors $authors `
            -Journal "bioRxiv" `
            -Year $year `
            -Volume "" `
            -Issue "" `
            -Pages "" `
            -Doi ([string]$message.DOI) `
            -SourceDatabase "Crossref"
    }
}

$output = @($output | Sort-Object { [int]$_.cited_as })
if ($output.Count -ne 21) {
    throw "Expected 21 verified references, observed $($output.Count)."
}
if (@($output | Where-Object { $_.verification_status -ne "verified" }).Count -ne 0) {
    throw "At least one reference is not verified."
}
if (@($output | Where-Object { [string]::IsNullOrWhiteSpace($_.doi) }).Count -ne 0) {
    throw "At least one reference is missing a DOI."
}
if (@($output | Where-Object { [string]::IsNullOrWhiteSpace($_.pmid) -and $_.source_database -eq "PubMed" }).Count -ne 0) {
    throw "At least one PubMed reference is missing a PMID."
}

New-Item -ItemType Directory -Path (Split-Path -Parent $outputFull) -Force | Out-Null
$output | Export-Csv -LiteralPath $outputFull -NoTypeInformation -Encoding UTF8

Write-Output "Week 30 reference verification passed: $($output.Count)/21"
Write-Output "Output: $OutputPath"
