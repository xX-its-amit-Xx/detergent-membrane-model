# Detergents from the molecule up (read this first if you are new)

**The one-sentence version.** A detergent is a molecule with a water-loving head and an oil-loving tail; put enough
of them near a cell membrane and they pull the membrane apart into tiny mixed droplets. The craft is that different
detergents pull on different membranes with different strength, so a *mixture* can be tuned.

## 1. The molecule: why a detergent exists at all
Water molecules hold each other by hydrogen bonds. An oily tail (a chain of carbon and hydrogen) cannot make
hydrogen bonds, so water has to arrange itself in a cage around it, and that ordering costs entropy (loss of freedom).
This is the **hydrophobic effect**: oily things clump not because they attract each other strongly, but because
clumping frees water. A detergent has an oily tail and a head that water likes (a charge, or a chain of ether oxygens
that hydrogen-bond to water, or sugar hydroxyls). It therefore sits where water meets something oily: an
interface.

* **Triton X-100 / NP-40**: a branched, ring-containing oily tail (octylphenol) plus a chain of about 9-10
  ethylene-oxide units, -CH2-CH2-O- (oxygens that bind water). No charge. "Nonionic".
* **Tween 20 / Tween 80**: a sorbitan ring carrying about 20 ethylene-oxide units in total and one fatty-acid
  chain (lauric, C12, or oleic, C18 with a kink). A huge head, one tail. Nonionic.
* **SDS** (sodium dodecyl sulfate): C12 tail, sulfate head with a full negative charge. Ionic.
* **Sodium deoxycholate and CHAPS**: *not* a head-and-tail shape. They are rigid steroid rings with the
  water-loving groups on one face and the oily face on the other ("facial amphiphiles"). They pack side by side,
  forming small micelles.
* **Octyl glucoside**: a short C8 tail on a glucose head. Nonionic and gentle, with a high critical micelle concentration.
* **Digitonin**: a steroid-like ring with a sugar chain that specifically binds cholesterol.

## 2. Micelles and the CMC: the first number to know
At low concentration detergent molecules float alone as **monomers**. Above a threshold, the **critical micelle
concentration (CMC)**, extra detergent assembles into **micelles**: balls of 50-150 molecules (the *aggregation
number*) with tails inside and heads outside. Below the CMC monomers can exist freely; above it the monomer
concentration stays roughly pinned at the CMC and every extra molecule goes into a micelle. Why a threshold? Because
the first few molecules that clump pay the cost of an incomplete oily core and cannot hide their tails, but a ball
big enough hides its tails fully and gains the hydrophobic-effect free energy. A cooperative, sharp transition.

* Long tails and no charge give low CMC (Tween 80: 0.022 mM read in pure water at 25 C, PMC10177830, and 0.013 mM in a plasma matrix; Tween 20: 0.030 mM in water, up to 0.071 mM in protein matrices; values differ with method and medium); short tails or charged heads give high CMC
  (octyl glucoside about 20-25 mM; SDS about 8 mM in pure water).
* **Salt** shields head-group repulsion, so ionic detergents form micelles at lower concentration (SDS: about 8
  mM in water, a few mM in physiological salt) but nonionics barely change. That is the Corrin-Harkins law in the model.
* **Mixtures** do not just average. If mixing two different heads reduces repulsion (an ionic head next to a
  nonionic one), the mixed micelle is more stable than either alone: the mixed CMC falls below both. That is the
  meaning of the interaction parameter beta (negative = synergy) in regular-solution theory.

## 3. The packing parameter: the shape that decides what forms
Israelachvili's packing parameter is `P = v / (a0 l)`: tail volume `v` divided by head area `a0` times tail length
`l`. A cone (big head, thin tail, P < 1/3) packs into spheres. A cylinder-like molecule (two tails, P near 1) packs
into flat bilayers - which is exactly what membrane lipids are. A detergent is a **cone**; a lipid is a
**cylinder**. Inserting cones into a flat cylinder-sheet forces the sheet to bend and, past a limit, break into
spheres. That is the geometry of solubilisation: it is why the same molecule that pins water at an interface also
dismantles a membrane.

## 4. The three stages of a membrane meeting a detergent (Lichtenberg)
Add detergent slowly to a suspension of lipid bilayers.
1. **Partitioning**: monomers dissolve into the bilayer (oily tail in the oily middle). The membrane swells but is
   intact. The bound ratio detergent:lipid grows linearly with monomer concentration.
2. **Saturation and coexistence**: at the effective ratio `Rsat` the bilayer cannot hold more; mixed
   lipid-detergent micelles start to peel off. Bilayer sheets and mixed micelles coexist.
3. **Solubilisation**: at `Rsol` the last bilayer is gone; everything is mixed micelles.

For a *cell*, the plasma membrane becomes leaky well before it dissolves (stage 1 to early stage 2), which is why
"lysis" (the cell spilling its contents) happens at lower detergent than "solubilisation" (the membrane being gone).
The model therefore has two terms: permeabilisation and solubilisation.

## 5. Why a host membrane and a virus's envelope differ
A virus with an envelope acquires it by budding out of a host cell, carrying host lipids plus its own proteins. So
the envelope is *host-derived*; but it is not an exact copy. Published lipidomes (measured compositions) show:
* HIV-1 particles have a cholesterol-to-phospholipid ratio of 0.83 vs 0.39 in the T-cell line they were grown in,
  and 33 % of phospholipid is sphingomyelin vs 10 % in the host cell (Brugger et al. 2006; whole cell, so partly an
  overestimate of enrichment over the plasma membrane).
* Influenza particles are about 52 % sterol and 18.5 % sphingolipid, vs 45 % and 13.7 % in the apical membrane of
  the kidney cells that grew them (Gerl et al. 2012).

**Cholesterol** is a flat, rigid, oily molecule that slides between lipid tails and straightens them; **sphingomyelin**
has long saturated tails and hydrogen-bond donors. Together they pack tightly (a "liquid-ordered" state), which
makes a detergent's job harder at low temperature - the basis of "detergent-resistant membranes". At body
temperature the ordering loosens. So we expect envelopes to be somewhat harder to dissolve than the host membrane
and the gap to be wider when cold. The size of the effect is the poorly known part of the model.

*A transferable principle*: the same pattern - a mixture of two molecules packs tighter than either alone - is why
butter melts over a range, why chocolate bloom happens, and why a lipid raft exists. Cooperative packing decides
solubility everywhere.

## 6. The capsid: a different kind of object
A capsid is a shell of folded protein. Proteins stay folded by many weak bonds (hydrogen bonds, salt bridges, the
hydrophobic effect burying oily side chains inside). Detergents attack in two ways: by competing for the buried
oily surfaces (denaturing; ionic detergents like SDS do this by wrapping the unfolded chain in a necklace of
micelles) or by simply sitting beside the protein (nonionic detergents mostly do this). This is why SDS-PAGE uses SDS
to unfold proteins but protocols that keep proteins and virus capsids intact use nonionic detergents. The model
drives capsid damage by the free **monomer** concentration, because ionic monomers bind cooperatively to proteins and
because a nonionic detergent's monomer concentration can never exceed its tiny CMC.

## 7. Why the problem is hard (the framing question)
Host lysis and envelope preservation pull the same lever in the same tube on nearly the same molecules. The only
levers for separating them are the difference in `kappa` (how hard each membrane is to saturate), the lipid
amounts that compete for the detergent, and time. Everything the model finds is therefore a window in
concentration (roughly "enough to saturate the host, not enough for the envelope"), and its width is set by how much
harder the envelope is. If that is small - and in our model it is - the window is narrow, which is why the answer
is sensitive to where the measurement is done (temperature, host lipid load).

## 8. Why a model and why these methods and not others
* **Why not just look up recipes?** Recipes are conditioned on one cell type and one goal; a model with stated
  assumptions says *why* and where it will break, and which assumptions to measure first.
* **Why equilibrium thermodynamics and not molecular dynamics?** Dynamics (Martini coarse-grained simulations of a
  patch with 100 detergents and 1000 lipids) can show *how* a membrane dissolves but needs microseconds and
  free-energy calculations to produce the numbers that this model takes as inputs (`Rsat`, `kappa`). This model is
  the layer that tells you which of those numbers to compute first.
* **Why Monte Carlo over ranges?** Because the honest state of knowledge is a range per number; a single "best"
  prediction would hide that most of the output variance comes from a few parameters.
* **What would break it?** Kinetics (large head groups act slowly), specific protein-detergent binding, and the
  fact that a real lysate is a thick mixture of proteins, nucleic acids and many membranes.

## Check yourself
1. Why does the free monomer concentration stop rising once micelles form?
2. Why is lysis of a cell possible before its membrane dissolves?
3. Why is digitonin a bad choice if the goal is to spare an envelope that is richer in cholesterol than the host?
   (Answer: it binds cholesterol, so more cholesterol means more damage - the model gives it a negative sensitivity `rho`.)
