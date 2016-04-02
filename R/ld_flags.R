Roptlib.system.file <- function(...){
	tools::file_path_as_absolute( base::system.file( ..., package = "Roptlib" ) )
}

Roptlib.LdFlags <- function() {
	shared.lib <- Roptlib.system.file("libs/Roptlib.so")
	#paste("-L", shared.lib, sep = "")
	shared.lib
}

LdFlags <- function() {
	cat(Roptlib.LdFlags())
}

