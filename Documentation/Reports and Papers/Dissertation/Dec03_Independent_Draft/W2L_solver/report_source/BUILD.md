# Building the worked example

Extract the source archive before building. Open a terminal in the directory that contains W2L_functional_subnetwork_worked_example.tex. Run the following commands with a TeX installation that includes TikZ, hyperref, fancyhdr, lmodern, geometry, booktabs, xcolor, graphicx, and amsmath.

~~~text
pdflatex -interaction=nonstopmode -halt-on-error W2L_functional_subnetwork_worked_example.tex
pdflatex -interaction=nonstopmode -halt-on-error W2L_functional_subnetwork_worked_example.tex
~~~

The ZIP contains the main file, every imported .tex section, and the vector figures used by the document. The circuit schematics compile directly from TikZ. No repository checkout, saved simulation, or network connection is needed to typeset the pages. The links labeled as local code or data resolve when W2L_solver is beside the PDF. The complete solver and evidence package is an attachment of the delivered PDF. Its CHECKPOINT.md supplies the current PowerShell walkthrough for the numerical examples. A clean LaTeX build reproduces the report pages; the delivery step adds the separate evidence attachment.

For the ground experiments and whole-network equivalents, use the GROUND_CHECKPOINT.md beside the solver scripts. The pre-rendered ground_knees.pdf and three neural figures are included in this source archive. To regenerate the figures, use plot_worked_example.py for the neural plots and ground_report.py for the ground comparison. Each accepts an explicit output directory. The ground plotter uses the raw ground_tests directory in the adjacent handoff.
