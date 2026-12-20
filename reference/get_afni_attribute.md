# Get AFNI Attribute from Extension

Extracts a specific attribute value from a parsed AFNI extension.

## Usage

``` r
get_afni_attribute(ext, attr_name)
```

## Arguments

- ext:

  A
  [`NiftiExtension-class`](https://bbuchsbaum.github.io/neuroim2/reference/NiftiExtension-class.md)
  object with ecode = 4, or an xml_document from
  [`parse_afni_extension`](https://bbuchsbaum.github.io/neuroim2/reference/parse_afni_extension.md).

- attr_name:

  Character string specifying the attribute name to retrieve (e.g.,
  "HISTORY_NOTE", "BRICK_LABS").

## Value

The attribute value, or NULL if not found. The type depends on the
attribute's ni_type in the XML.

## Examples

``` r
afni_xml <- paste0('<?xml version="1.0"?><AFNI_attributes>',
  '<AFNI_atr atr_name="HISTORY_NOTE" ni_type="String">made in R</AFNI_atr>',
  '<AFNI_atr atr_name="TR" ni_type="float">2</AFNI_atr></AFNI_attributes>')
afni_ext <- NiftiExtension(ecode = 4L, data = afni_xml)
if (requireNamespace("xml2", quietly = TRUE)) {
  get_afni_attribute(afni_ext, "HISTORY_NOTE")
  get_afni_attribute(afni_ext, "TR")
}
#> [1] 2
```
