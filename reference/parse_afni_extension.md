# Parse AFNI Extension

Parses an AFNI extension (ecode = 4) containing XML-formatted
attributes.

## Usage

``` r
parse_afni_extension(ext, as_xml = TRUE)
```

## Arguments

- ext:

  A
  [`NiftiExtension-class`](https://bbuchsbaum.github.io/neuroim2/reference/NiftiExtension-class.md)
  object with ecode = 4.

- as_xml:

  Logical; if TRUE (default) and xml2 is available, returns an
  xml_document object. Otherwise returns the raw XML string.

## Value

If `as_xml = TRUE` and xml2 is available, returns an xml_document.
Otherwise returns a character string containing the XML.

## Details

AFNI stores dataset attributes in an XML format within the NIfTI
extension. The XML contains elements like HISTORY_NOTE, volume labels,
tagged points, and other AFNI-specific metadata.

## See also

[`get_afni_attribute`](https://bbuchsbaum.github.io/neuroim2/reference/get_afni_attribute.md)
for extracting specific AFNI attributes.

## Examples

``` r
# An AFNI extension (ecode 4); from a file, take it with
# extension(read_vol(file), 4)[[1]]
afni_xml <- paste0('<?xml version="1.0"?><AFNI_attributes>',
  '<AFNI_atr atr_name="HISTORY_NOTE" ni_type="String">made in R</AFNI_atr>',
  '<AFNI_atr atr_name="TR" ni_type="float">2</AFNI_atr></AFNI_attributes>')
afni_ext <- NiftiExtension(ecode = 4L, data = afni_xml)
parse_afni_extension(afni_ext, as_xml = FALSE)
#> [1] "<?xml version=\"1.0\"?><AFNI_attributes><AFNI_atr atr_name=\"HISTORY_NOTE\" ni_type=\"String\">made in R</AFNI_atr><AFNI_atr atr_name=\"TR\" ni_type=\"float\">2</AFNI_atr></AFNI_attributes>"
if (requireNamespace("xml2", quietly = TRUE)) {
  parsed <- parse_afni_extension(afni_ext)
}
```
