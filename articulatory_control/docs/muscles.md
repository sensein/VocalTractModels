# Muscles: jaw, tongue, and lips

## Jaw and tongue (`vt/muscles.py`)
Five coordinates of the tract model (jaw opening, tongue body front-back and height, tongue tip front-back and height) are masses on passive springs, moved by ten muscles: posterior and anterior genioglossus, styloglossus, hyoglossus, mylohyoid, superior and inferior longitudinal, transverse, jaw closers, and jaw openers. Lines of pull follow the attachments. Force grows with activation and stretch and falls with shortening speed, and activation follows its command with a 25 ms time constant. The palate pushes back on the tongue.

- The attachments on the chin and hyoid were read from the film. The attachment of the styloglossus is estimated.
- Tongue mass is 160 g ([Gérard, Wilhelms-Tricarico, Perrier, and Payan](https://arxiv.org/abs/physics/0606148)). Forces go up to 4 N per tongue muscle, the size used in that model (1 to 4 N). Stiffness, damping, jaw values, and insertions are assumptions.
- The tongue body is a rigid disk. Real tongue tissue keeps its volume and changes shape, and that enters here only as a fixed sideways part of each pull.

## Fits (`film/muscle_fit.py`)
1. **Following the film.** Activations found by gradient descent move the jaw and tongue along the film's paths to within 0.04 to 0.2 mm in the items and 0.04 to 0.4 mm in the sentences (largest 1.1 mm, tongue tip height). With ten muscles for five coordinates this is expected and is not evidence for the model.
2. **Agreement with recordings from tongue muscles.** No such recordings entered the fit. Waltl and Hoole ([2008](https://www.phonetik.uni-muenchen.de/~hoole/pdf/waltlhoole_issp2008-105.pdf); five German speakers, read) found the posterior genioglossus most active in high front vowels, the hyoglossus in low and back vowels, the styloglossus in high back vowels, and the anterior genioglossus in high front vowels. The first two come out of the fit (posterior genioglossus 16% in /i/ and 2% in /ɑ/; hyoglossus 36% in /ɑ/ and 2% in /i/). The last two do not: both are largest in /ɑ/. The styloglossus is second in /ʊ/ and /u/. A rigid tongue body that can only be pulled back and down by several muscles together is a likely reason: in the tongue that deforms (`docs/tongue.md`) the styloglossus is low in /ɑ/ and highest in /u/.
3. **What the film leaves open.** Five solutions from other starting points or with a preference for co-contraction follow the film equally well. The pattern across items is the same for the tongue muscles (r = 0.89 to 0.99) and less so for the jaw muscles (0.61 and 0.56). The overall level is free: mean activation runs from 10 to 15%. Solutions with more co-contraction are stiffer. A 0.5 N push moves the tongue 2.5 mm in the solution with least activation and 2.1 mm with co-contraction, so a load experiment could measure what the film cannot.
4. **One constant command per phoneme.** With one set of constant activations per phoneme (three or four per item) and free onset times, the muscles follow the film to within 0.3 to 0.5 mm. Constant position targets through critically damped articulators do nearly as well (0.4 to 0.7 mm). The film therefore does not need moment-by-moment planning of the path. The tongue's slide during /k/ closures (up to 4 mm) also appears with constant commands of either kind, so it does not show a planned loop.

## Facial muscles (`vt/face.py`)
Four more coordinates (upper lip, lower lip relative to the jaw, protrusion of both lips, and spreading of the lip corners) are moved by seven muscles.

| Muscle | Action in the model |
|---|---|
| Orbicularis oris, peripheral part | Pushes the lips forward and draws the corners in |
| Orbicularis oris, marginal part, upper and lower | Closes the lips |
| Mentalis | Lifts and protrudes the lower lip |
| Levator labii superioris | Lifts the upper lip |
| Depressor labii inferioris | Lowers the lower lip |
| Risorius and buccinator (one unit) | Draws the corners out and back |

- The split of the orbicularis oris follows a finite element study in which its peripheral part protruded the lips and its superficial part closed them ([Nazari and colleagues](https://arxiv.org/abs/1307.2548), read).
- The marginal part is a ring: it grows stronger as the lips part, and part of its pull acts on both lips and on the jaw.
- Lips that touch push back (0.5 N per cm). Masses (12 to 25 g), stiffness (0.35 to 0.5 N per cm), and forces (0.5 to 1 N) are plausible sizes, not measurements.
- Spreading widens the lip opening and shortens the lip tube a little. The film shows protrusion from the side. It does not show the corners.

## Soft palate, hyoid, larynx, and pharyngeal wall (`vt/neck.py`, `film/fit_neck.py`)
Eleven muscles act on five coordinates: closing of the soft palate, hyoid front-back and height, larynx height, and the rear wall. They are the levator veli palatini, palatoglossus, palatopharyngeus, superior and middle constrictor, geniohyoid, anterior digastric, stylohyoid with the posterior digastric, sternohyoid with the omohyoid, thyrohyoid, and sternothyroid. Directions follow anatomy. Forces, stiffness, and mass are assumptions.

- The smallest activations that produce the traced movement follow both sentences to within 0.1 mm. With eleven muscles for five coordinates this is no evidence for the model.
- The levator is at about 30% in oral sounds and near 0 in /n/. Once the port is shut, a stronger pull would not show.
- In the film, 99% of the movement of the rear wall between the soft palate and the tongue root is movement of the neck. What is left is 0.13 mm, so the film says nothing about the constrictors there. The trace of the wall leans on the spine, which also limits what could be seen.
- At a fixed posture most activations could change by more than half of their range, as long as the opposing muscles change with them (`results/neck_muscles.json`). Only recordings from muscles, or loads, could settle their level.

## Controllers with muscle commands (`control/muscle.py`)
The four control laws now send 17 activations, with positions for the velum and larynx height only. Each controller has a static model of the muscles, which says how a small change of activation moves the resting posture. DIVA stores activations. The state-based laws predict movement with the muscle model and compute the force that moves the estimated state. Muscles already at rest cannot relax further, so their share of a correction goes to the others.

### Results (`experiments/muscle_control.py`)
Predictions were written first (`PREDICTIONS.md`, M1 to M5 and L1 to L4).

| Prediction | Outcome |
|---|---|
| M1. As close to the film as position commands, but slower to learn | First half held: 0.5 to 1.2 mm per articulator, against 0.5 to 1.7 mm; F1 and F2 within 4.6 and 2.8%, against 5.1 and 3.5%. Second half failed: both are near their final error after about 10 trials |
| M2. Response to shifted F1 is 20 to 40 ms later and of similar size | Size held (DIVA 21% of the shift after 0.9 s, against 23%). The delay is only 10 ms (175 against 165 ms) |
| M3. Stored change transfers less evenly to other vowels | Held weakly. Relative to /ɛ/: 0.6 to 1.4 in /ɪ, æ, ɑ, ʊ/, against 0.9 to 1.4. In /i/ and /u/ the same change moves F1 about three times as much with either kind of command |
| M4. Co-contraction resists a jaw load before feedback can | Held. With strong co-contraction a 1 N pull moves the jaw 2.6 mm instead of 4.7 mm during /p/, and the difference is already 24% after 20 ms. Lip closure lasts 75 ms instead of 45 ms (90 ms without load) |
| M5. Stiffness costs effort | Held. That stiffness costs about eight times the squared activation. Feedback at the gains used here costs nothing and adds only 5 to 10 ms of closure |
| L1. Peripheral orbicularis oris in rounded vowels, risorius and buccinator in /æ, ɛ/ | Half held. The first is 40% in /u/, 23% in /ʊ/, and 3% in /æ/ and /ɛ/. The second is largest in /u/ (16%), where it opposes the first, and 3% in /æ/ and /ɛ/ |
| L2. The film cannot fix spreading | Held. Spreading the corners by 3 mm changes the formants of /i, ɪ, ɛ, æ/ by 0.2 to 1.5%, below the 3 to 4% error of the shape-to-sound model. In /u/ it would change F2 by 7% |
| L3. A jaw load pulls the upper lip down before feedback, more in /p/ | Held: 0.32 mm after 40 ms in /p/ and 0.09 mm in the vowel, for 1 N. Read: with 4 N, Gomi and colleagues ([2002](https://www.psych.mcgill.ca/labs/mcl/pdf/Gomi2002_JPho.pdf)) found 0.9 and 1.4 mm in a bilabial fricative and 0.3 and 0.4 mm in /a/. The ring was built with that study in mind, so the direction is not independent evidence. The sizes were not fitted |
| L4. No difference in the lips' share of the F1 response | Held for the lips. The jaw takes more of the response with muscles (1.7 against 1.1 mm) and the tongue less |

- **State feedback and delay.** With muscles, the response of state feedback to the shifted F1 rings at about 10 Hz, the period of the 100 ms auditory delay, and position commands show little of this. Its gain was set for position commands. Muscle lag leaves it less room before it becomes unstable, so an upper limit on auditory gain follows from the muscles as well as from the delay.
- **What the comparison says.** Movement in the film and slow formant responses look the same whether commands are positions or activations, so such data cannot tell the two apart. Loads can.
- **After the lips were traced again.** The film items were run again with the corrected lips (`docs/film.md`). The peripheral orbicularis oris rose from 28 to 40% in /u/, and the conclusions stayed the same. Protrusion is set to 0.1 cm at the median of the vowels, and the model cannot go below 0. In /æ/ and in about half of the /ɛ/ items the traced lips are 0 to 2.6 mm behind that limit, and the model keeps the lips about 1 mm too far forward. Drawing the lips back this far would need the spreading muscles to shorten the lips, which the model does only a little. The shift, adaptation, and load experiments do not use the film and were not repeated.
- **Changes made after first runs.** The learning lead (60 to 80 ms) and the sharing rule for resting muscles were chosen on two film items. In the first run the jaw closed the lips on its own in /p/, because the lip muscles lost too much force at closure and the goal asked for 2 mm of compression. Lip force, contact stiffness, and that goal (now 0.8 mm) were then changed, and all experiments were run again. The jaw load results with strong co-contraction changed little (2.7 to 2.6 mm in /p/); with little co-contraction the jaw moves more than in the first run (4.7 against 3.0 mm).

## Not done
- No facial muscle recordings were compared with the model.
- Pulling the lips back against the teeth in spread or open vowels is not modeled beyond the neutral position.
- The sentences were run with muscle commands without feedback only (`film/shared_targets.py`).
- The deformable tongue (`docs/tongue.md`) is not yet inside the control loop and has no contact with the teeth. The lips and face are still points on springs.
