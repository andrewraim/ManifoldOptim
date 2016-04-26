Roptlib.system.file <- function(...){
	tools::file_path_as_absolute( base::system.file( ..., package = "Roptlib" ) )
}

Roptlib.LdFlags <- function() {
	Roptlib.system.file("libs/Roptlib.so")
}

LdFlags <- function() {
	cat(Roptlib.LdFlags())
}

