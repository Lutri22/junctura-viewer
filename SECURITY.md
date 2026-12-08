# Security policy

Junctura Viewer runs entirely in the browser. Files you open are read locally and are never uploaded, and the page loads nothing from other sites. The `junctura` command reads the files and URLs you give it, and contacts the Ensembl REST API only when you pass `--ensembl`.

If you find a security problem, for example a crafted caller output, report or BAM file that runs script in the page, please report it privately through GitHub's **Report a vulnerability** button on the Security tab of this repository rather than in a public issue. You should get a reply within a week.
