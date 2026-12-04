# Configuration

The files ending in `.example.json` are templates. Copy the relevant template
to a private, writable location and fill in the paths and settings for your
installation. See [site configuration](../docs/site-configuration.md) and the
[getting-started guide](../docs/getting-started.md).

On cbbdev12, the existing site configuration is:

```text
/home/tolstoy/DEEPCLUST.dir/github/deepclust-discussions/config/site.json
```

**Access is required.** The file is currently readable only by its owner, and
the databases, tools and other resources it references may have separate access
restrictions. Having an account on cbbdev12 does not guarantee access to the
file or those resources. Users without access should create their own private
site configuration from [`site.example.json`](site.example.json), with paths
they can read and their own writable locations for results and scratch files.
Do not put passwords or tokens in a site configuration.
