"""Where the film and everything derived from its frames or sound is kept. The film itself is a separate dataset."""
import os
DATA = os.environ.get('FILM_DATA', 'data/film')
