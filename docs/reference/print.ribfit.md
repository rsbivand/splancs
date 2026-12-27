# Display the fit from tribble()

Display the fit from `tribble`

## Usage

``` r
# S3 method for class 'ribfit'
print(x, ...)
```

## Arguments

- x:

  An object returned from `tribble`

- ...:

  optional arguments to pass through to
  [`print()`](https://rdrr.io/r/base/print.html)

## Details

The parameter estimates and log-likelihood for the raised incidence
model are displayed. The likelihood ratio, D = 2\*(L-Lo), is also given.
This function is called whenever `print` operates on an object with
class `ribfit`.

## See also

[`tribble`](https://rsbivand.github.io/splancs/reference/tribble.md)

## References

Rowlingson, B. and Diggle, P. 1993 Splancs: spatial point pattern
analysis code in S-Plus. Computers and Geosciences, 19, 627-655; the
original sources can be accessed at:
<https://www.maths.lancs.ac.uk/~rowlings/Splancs/>. See also Bivand, R.
and Gebhardt, A. 2000 Implementing functions for spatial statistical
analysis using the R language. Journal of Geographical Systems, 2,
307-317.
