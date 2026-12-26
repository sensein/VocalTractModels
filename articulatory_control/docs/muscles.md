# Jaw and tongue muscles

## Model (`vt/muscles.py`)
Five coordinates of the tract model (jaw opening, tongue body front-back and height, tongue tip front-back and height) are masses on passive springs, moved by ten muscles: posterior and anterior genioglossus, styloglossus, hyoglossus, mylohyoid, superior and inferior longitudinal, transverse, jaw closers, and jaw openers. Lines of pull follow the attachments. Force grows with activation and stretch and falls with shortening speed, and activation follows its command with a 25 ms time constant. The palate pushes back on the tongue.

- The attachments on the chin and hyoid were read from the film. The attachment of the styloglossus is estimated.
- Tongue mass is 160 g ([Payan and Perrier](https://arxiv.org/pdf/physics/0606148)). Forces go up to 4 N per tongue muscle, the size used in that model (1 to 4 N). Stiffness, damping, jaw values, and insertions are assumptions.
- The tongue body is a rigid disk. Real tongue tissue keeps its volume and changes shape, and that enters here only as a fixed sideways part of each pull.

## Fits (`film/muscle_fit.py`)
1. **Following the film.** Activations found by gradient descent move the jaw and tongue along the film's paths to within 0.03 mm at the median (largest 1.2 mm, tongue tip height). With ten muscles for five coordinates this is expected and is not evidence for the model.
2. **Agreement with recordings from tongue muscles.** No such recordings entered the fit. Waltl and Hoole ([2008](https://www.phonetik.uni-muenchen.de/~hoole/pdf/waltlhoole_issp2008-105.pdf); five German speakers, read) found the posterior genioglossus most active in high front vowels, the hyoglossus in low and back vowels, the styloglossus in high back vowels, and the anterior genioglossus in high front vowels. The first two come out of the fit (posterior genioglossus 15% in /i/ and 1% in /ɑ/; hyoglossus 34% in /ɑ/ and 2% in /i/). The last two do not: both are largest in /ɑ/. The styloglossus is second in /ʊ/ and /u/. A rigid tongue body that can only be pulled back and down by several muscles together is a likely reason.
3. **What the film leaves open.** Five solutions from other starting points or with a preference for co-contraction follow the film equally well. The pattern across items is the same for the tongue muscles (r = 0.90 to 0.99) and less so for the jaw muscles (0.58 and 0.56). The overall level is free: mean activation runs from 10 to 15%. Solutions with more co-contraction are stiffer. A 0.5 N push moves the tongue 2.5 mm in the solution with least activation and 2.1 mm with co-contraction, so a load experiment could measure what the film cannot.
4. **One constant command per phoneme.** With one set of constant activations per phoneme (three or four per item) and free onset times, the muscles follow the film to within 0.3 to 0.5 mm. Constant position targets through critically damped articulators do nearly as well (0.4 to 0.7 mm). The film therefore does not need moment-by-moment planning of the path. The tongue's slide during /k/ closures (up to 4 mm) also appears with constant commands of either kind, so it does not show a planned loop.

## Not done
- The controllers still send position commands; muscles are not yet inside the feedback loop.
- A finite element tongue, such as the models in ArtiSynth or by Buchaillard, Perrier, and Payan (2009), would remove the rigid-body limit. It is far slower, so a learned stand-in would be trained from its simulations.
