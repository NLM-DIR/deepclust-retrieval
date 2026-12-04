# Configuration

The files ending in `.example.json` are templates. Copy the relevant template
to a private, writable location and fill in the paths and settings for your
installation. See [site configuration](../docs/site-configuration.md) and the
[getting-started guide](../docs/getting-started.md).

On cbbdev12, the existing site configuration is:

```text
/home/tolstoy/DEEPCLUST.dir/github/deepclust-discussions/config/site.json
```

The file is readable by users on cbbdev12. **Access to referenced databases,
tools and other resources is separate:** having an account on the host does not
guarantee access to them. For user-specific settings, create your own private
configuration from [`site.example.json`](site.example.json), with paths you can
read and your own writable locations for results and scratch files. Do not put
passwords or tokens in a site configuration.
