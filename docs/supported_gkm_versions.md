# Supported GKM versions

!!! note "Specification versions"
    When reading the [VRS](https://vrs.ga4gh.org/en/latest/) or
    [Cat-VRS](https://cat-vrs.ga4gh.org/en/latest/) documentation, select the
    version reported by your Variation Normalizer instance at `/service-info`.
    Check `specMetadata.vrsVersion` for VRS and `specMetadata.catVrsVersion`
    for Cat-VRS.

| variation-normalization branch | variation-normalizer version | gene-normalizer version | VRS version | Cat-VRS version |
| ---- | --- | ---- | --- | --- |
| [main](https://github.com/cancervariants/variation-normalization/tree/main) | >=0.14.Z | >=0.9.Z | [2.0](https://github.com/ga4gh/vrs/tree/2.0) | 1.0.0 (when `catVrsVersion` is present) |

## Previous VRS versions

These older packages are **no longer maintained**:

| variation-normalization branch | variation-normalizer version | gene-normalizer version | VRS version |
| ---- | --- | ---- | --- |
| [vrs-1.3](https://github.com/cancervariants/variation-normalization/tree/vrs-1.3) | 0.6.Z | 0.1.Z | [1.3](https://github.com/ga4gh/vrs/tree/1.3) |

See the [changelog](changelog.md) for release notes.
