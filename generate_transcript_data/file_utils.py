import gzip


def open_text(filename):
    """ Open a file for reading as text, gzipped if the name ends in '.gz' """
    if filename.endswith(".gz"):
        return gzip.open(filename, "rt")
    return open(filename)
