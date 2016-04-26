Roptlib.system.file <- function(...){
	tools::file_path_as_absolute( base::system.file( ..., package = "Roptlib" ) )
}

#' @export
Roptlib.LdFlags <- function() {
	Roptlib.system.file("libs/Roptlib.so")
}

#' @export
LdFlags <- function() {
	cat(Roptlib.LdFlags())
}

