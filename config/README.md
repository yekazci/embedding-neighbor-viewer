# config/

Store explicit, reusable analysis configuration here when configuration is useful.

Examples include:

- parameter sets;
- dataset-specific settings;
- pipeline configuration;
- paths that should not be hard-coded repeatedly;
- analysis options reused across scripts.

Do not move parameters into configuration files merely for architectural neatness.

Use configuration when it improves reproducibility, reuse, or delegation.

Environment-specific interpreter and library paths should normally remain in the relevant execution guide rather than being mixed into scientific analysis configuration.
