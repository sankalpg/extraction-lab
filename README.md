# Extraction Lab

An interactive, science-based simulator of coffee extraction. Pick a method (espresso, pour-over, immersion), set grind, temperature, pressure, ratio, bloom and pours, then scrub time to see which compound groups have reached the cup and where to stop.

## Run it

Open `index.html`. It is a single self-contained page with no build step and no dependencies.

To edit: change `src.html` (page and charts) or `model.js` (the extraction model), then rebuild `index.html` by inlining the model:

```sh
python3 -c "s=open('src.html').read();m=open('model.js').read();open('index.html','w').write(s.replace('/*__MODEL__*/',m))"
```

## The model in brief

- Two pools per particle, fast surface cells and slow kernel diffusion, after Moroney et al. (2015, 2016).
- Darcy flow through the bed, with a clogging heuristic for too-fine espresso grinds after Cameron et al. (2020).
- Compound-specific speeds ordered as measured by Schmieder et al. (2023), Ludwig et al. (2012) and Sánchez López et al. (2014, 2016).
- Per-compound contents and speeds, the bloom effect and the flavour bars are illustrative assumptions. The page marks every claim as Measured or Assumption and lists all sources.

This is an educational model, not a predictor. Trust your refractometer and your tongue.
