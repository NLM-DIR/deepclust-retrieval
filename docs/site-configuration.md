# Site configuration

Store machine-specific paths and server/database names in one private JSON file.
The tracked [`config/site.example.json`](../config/site.example.json) documents
the keys. Keep actual site values in a private project or another private location,
and provide that file's path explicitly as `SITE_CONFIG`.
Paths to databases, caches, software, and writable output must be selected for
your installation. Do not put credentials in this file.

```bash
export SITE_CONFIG=/ABSOLUTE/PATH/TO/PRIVATE/site.json
cp config/site.example.json "$SITE_CONFIG"
# Edit the private file and replace each setting you intend to use.
```

Public examples and historical run records use placeholders such as
`{{site.paths.representatives}}` and `{{site.hosts.compute}}`. In shell commands
and prose, substitute the corresponding value from the local configuration.
For JSON job configurations or JSON provenance, render them using:

```bash
python scripts/deepclust/common/site_config.py \
  --site-config "$SITE_CONFIG" \
  --input config/hmm-shard-search.example.json \
  --output /YOUR/WRITABLE/WORKSPACE/hmm-shard-search.json
```

Replace the output path before running the command, and fill in the job-specific
input, output and resource settings in the resulting JSON. The renderer refuses
to overwrite an existing file and reports missing or unfilled site settings.
Use the rendered JSON as input to the corresponding job launcher. The same
renderer can reconstruct recorded paths in the JSON provenance using the site
configuration associated with that run; it does not make historical paths
available at a different site.

The internal NR retrieval script accepts `--site-config "$SITE_CONFIG"` for
its ID server, ID database, GLink URL, and database user. Explicit
`--server`, `--database`, `--glink-url`, and `--user` arguments override
individual values. Its other required inputs and output paths remain explicit.
The BFVD GLink mapper accepts the ID server, database, and GLink endpoint through
explicit arguments; obtain site-specific ID values from the site configuration.

The current working tree uses placeholders; existing Git history is unchanged.
