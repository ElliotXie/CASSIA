# Annotation Boost Agent

from .annotation_boost import (
    runCASSIA_annotationboost,
    runCASSIA_annotationboost_additional_task,
    iterative_marker_analysis
)


def runSuperAnnotationBoost(*args, **kwargs):
    """Run Super Annotation Boost; see ``super_annotation_boost`` for the arguments.

    Loaded on first use: it needs scanpy, which takes about ten seconds to import
    and would delay ``import CASSIA`` and every ``cassia`` command.
    """
    from .super_annotation_boost import runSuperAnnotationBoost as run

    return run(*args, **kwargs)


# Alias for backward compatibility
runCASSIA_super_annotation_boost = runSuperAnnotationBoost

__all__ = [
    'runCASSIA_annotationboost',
    'runCASSIA_annotationboost_additional_task',
    'iterative_marker_analysis',
    'runSuperAnnotationBoost',
    'runCASSIA_super_annotation_boost',
]
