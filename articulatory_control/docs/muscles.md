# Step to a muscle-based vocal tract

Outline only; nothing here has been run.

1. Replace the critically damped articulators by muscle-driven ones while keeping the geometry, airflow, sound, and controllers. Start with the jaw and hyoid as rigid bodies with Hill-type or equilibrium-point muscles, and the tongue body as a mass moved by genioglossus (posterior and anterior), styloglossus, hyoglossus, and mylohyoid lines of action. The film gives jaw, hyoid, and tongue body motion to fit.
2. Fit activations to the film by gradient descent, with activation cost, as done now for posture. Report how many activation patterns fit equally well.
3. Move the tongue to a finite element model. Candidates: ArtiSynth (jaw-tongue-hyoid models with inverse, tracking-based estimation of muscle activation; Stavness et al., 2012), and the finite element tongue of Buchaillard, Perrier, and Payan (2009). Both are far slower than the present plant, so train a learned forward model from their simulations and keep the controllers unchanged.
4. Questions that need muscles: whether undershoot and curved tongue paths come from the command or from tissue; whether the jaw's constancy at /t/ is planned or follows from stiffness; how much closure force the intraoral pressure demands; and whether learning over muscles reaches the same postures.
