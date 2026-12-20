# List AFNI Attributes in Extension

Returns a character vector of all attribute names in an AFNI extension.

## Usage

``` r
list_afni_attributes(ext)
```

## Arguments

- ext:

  A
  [`NiftiExtension-class`](https://bbuchsbaum.github.io/neuroim2/reference/NiftiExtension-class.md)
  object with ecode = 4, or an xml_document from
  [`parse_afni_extension`](https://bbuchsbaum.github.io/neuroim2/reference/parse_afni_extension.md).

## Value

Character vector of attribute names.

## Examples

``` r
afni_xml <- paste0('<?xml version="1.0"?><AFNI_attributes>',
  '<AFNI_atr atr_name="HISTORY_NOTE" ni_type="String">made in R</AFNI_atr>',
  '<AFNI_atr atr_name="TR" ni_type="float">2</AFNI_atr></AFNI_attributes>')
afni_ext <- NiftiExtension(ecode = 4L, data = afni_xml)
if (requireNamespace("xml2", quietly = TRUE)) {
  list_afni_attributes(afni_ext)
}
#> [1] "HISTORY_NOTE" "TR"          
```
