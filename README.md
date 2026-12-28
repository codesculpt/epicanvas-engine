# Epicanvas R engine

The R code behind Epicanvas, a desktop workbench for epidemiologists. It holds the analysis methods, their guides,
examples and reference checks, and the small server that the desktop app starts and talks to.

## Licence

Copyright (C) 2026 CodeSculpt.

This is free software: you can redistribute it and modify it under the terms of the GNU General Public License as
published by the Free Software Foundation, either version 2 of the License or, at your option, any later version. It comes
without any warranty, not even the implied warranty of merchantability or fitness for a particular purpose. The licence is
in the file COPYING.

### What the engine writes for you is yours

As an additional permission, CodeSculpt lets you use, change and share everything the engine writes for you on any terms you
like: results, tables, figures, reports, saved projects, and the R code it prints for an analysis. This holds even where that
output contains parts of the engine's own text. The permission does not cover the engine itself.

## What this licence covers

It covers the files in this folder. The Epicanvas desktop app, its Python engine and its simulation kernel are separate
programs under their own terms. The app starts R as a separate process and exchanges messages with it over a local network
connection. For agent-based simulations the engine starts the kernel as a separate program, passes it numbers on the command
line and reads back a table. Every other method works without the kernel.

The engine contains no R packages and copies no code from them. `packages.R` installs the ones you need from CRAN, each under
its own licence.

## Running it

R 4.2 or later is needed.

    Rscript --vanilla packages.R install . /path/to/library all
    Rscript --vanilla server.R . PORT TOKEN

The server connects to PORT on this computer, sends TOKEN, and then reads one JSON request per line and answers each with one
line of JSON.

- `core.R` defines how a method is registered, and `methods/` holds the methods.
- `guide.txt` holds the guide for each method, `examples.R` a worked example and `review.R` the review notes.
- `checks.csv` lists the reference checks and their latest results. `tested.csv` lists the package versions they ran with.

`basemap.rds` holds coasts, borders, rivers, roads and towns from Natural Earth (naturalearthdata.com), which is in the public domain. The practice line list is made up.
