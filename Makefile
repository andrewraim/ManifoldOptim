PROJNAME := Roptlib

## See http://kbroman.org/pkg_primer/pages/docs.html
## for help on generating Roxygen2 documentation
manual:
	R -e 'library(devtools); document(roclets = c("collate", "rd"))'

pdf: doc
	R CMD Rd2pdf --force --no-preview --output=$(PROJNAME).pdf .

clean:
	rm -rf man $(PROJNAME).pdf
