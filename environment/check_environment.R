required <- read.delim('environment/required_packages.tsv', colClasses = 'character',
                       check.names = FALSE, na.strings = '', quote = '')
installed <- vapply(required$Package, function(package) {
    desc <- suppressWarnings(packageDescription(package))
    if (is.list(desc)) desc$Version else NA_character_
}, character(1))
status <- ifelse(is.na(installed), 'missing', ifelse(installed == required$Version, 'match', 'different version'))
cat('R:', as.character(getRversion()), '(reference: 4.5.2)\n')
print(data.frame(package = required$Package, expected = required$Version,
                 installed = unname(installed), status), row.names = FALSE)
if (anyNA(installed)) quit(status = 1)
