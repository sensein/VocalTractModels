# Choice of synthesizer

SPARC (Speech Articulatory Coding; Cho et al., arXiv 2406.12998) codes speech as 12 EMA channels (upper and lower lip, lower incisor, tongue tip, blade, and dorsum), pitch, and loudness at 50 Hz. The paper as read models no velum, larynx, subglottal pressure, or airflow; voice onset time is changed by shifting the loudness trace. It is a learned map from articulator traces to sound, so it cannot answer questions about aerodynamics, and an x-ray outline has no place for its pharynx.

The synthesizer here is therefore built from physics:
- midsagittal geometry after Mermelstein (1973) and Rubin, Baer, and Mermelstein (1981), with walls and tongue taken from the film speaker;
- lossless eigenvalue formants (differentiable) checked against a lossy chain matrix with yielding walls and a nasal branch;
- a pressure-flow circuit with subglottal pressure, glottal and oral constrictions, velopharyngeal port, yielding walls, and voicing thresholds from Westbury and Keating (1986).

SPARC remains useful in two roles: as a perceptual-quality renderer driven by the six points of the model that match its sensors, and as an independent estimate of tongue tip position from the film's sound track, which the x-ray hides. Its weights are on huggingface.co, which this machine cannot reach.

VocalTractLab is the natural independent check of the geometry and sound; its Python package is third-party and was not installed.
