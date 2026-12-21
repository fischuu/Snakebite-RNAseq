def salmon_library_type(setting):
    """Salmon's name for how the libraries are stranded. With "auto", salmon finds it out from its own mapping"""
    return dict(auto="A", unstranded="IU", forward="ISF", reverse="ISR")[setting]
