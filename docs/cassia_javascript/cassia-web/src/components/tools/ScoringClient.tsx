import { ToolPage } from '@/components/layout/ToolPage'
import { useState, useRef, type ChangeEvent, useEffect } from 'react';
import { useApiKeyStore, type Provider } from '@/lib/stores/api-key-store';
import type { ReasoningEffort } from '@/lib/config/model-presets';
import { parseCSV } from '@/lib/utils/csv-parser';
import { Button } from '@/components/ui/button';
import { Card, CardContent, CardHeader, CardTitle } from '@/components/ui/card';
import { Input } from '@/components/ui/input';
import { ArrowLeft, Play, HelpCircle, Target, Upload, Download, Zap, CheckCircle, AlertCircle, Loader2, Square, Settings, FileText, Key } from 'lucide-react';
import { AgentModelSelector } from '@/components/AgentModelSelector';
import { MODELS } from '@/lib/config/model-data';

export default function ScoringClient() {
    const selectedCustomPreset = useApiKeyStore((state) => state.selectedCustomPreset);
    const globalProvider = useApiKeyStore((state) => state.provider);
    const globalModel = useApiKeyStore((state) => state.model);
    const loadApiKeys = useApiKeyStore((state) => state.loadApiKeys);


    // State management
    const [apiKey, setApiKey] = useState('');
    const [provider, setProvider] = useState<Provider>('openrouter');
    const [model, setModel] = useState<string>(MODELS.openrouter.fast);
    const [customBaseUrl, setCustomBaseUrl] = useState('');
    const [reasoningEffort, setReasoningEffort] = useState<ReasoningEffort | null>(null);
    const [maxWorkers, setMaxWorkers] = useState(4);
    const [maxRetries, setMaxRetries] = useState(1);
    const [csvFile, setCsvFile] = useState<File | null>(null);
    const [csvData, setCsvData] = useState<any[]>([]);
    const [isLoading, setIsLoading] = useState(false);
    const [results, setResults] = useState<any>(null);
    const [error, setError] = useState<string | null>(null);
    const [progress, setProgress] = useState({ completed: 0, total: 0, percentage: 0 });
    const [isTestingApi, setIsTestingApi] = useState(false);
    const [testStatus, setTestStatus] = useState<'idle' | 'success' | 'error'>('idle');
    const [testErrorMessage, setTestErrorMessage] = useState<string>('');

    const abortControllerRef = useRef<AbortController | null>(null);

    // Load API key from account state
    const [isLoadingKeys, setIsLoadingKeys] = useState(false);
    const [loadKeyStatus, setLoadKeyStatus] = useState<'idle' | 'success' | 'error'>('idle');
    const [loadKeyError, setLoadKeyError] = useState('');

    // Initialize with global settings
    useEffect(() => {
        if (globalProvider) {
            setProvider(globalProvider);
        }
        if (globalModel) {
            setModel(globalModel);
        }
    }, [globalProvider, globalModel]);

    // Always use the key that belongs to the selected provider
    useEffect(() => {
        setApiKey(useApiKeyStore.getState().getApiKey(provider));
    }, [provider, selectedCustomPreset]);

    const handleFileUpload = (e: ChangeEvent<HTMLInputElement>) => {
        const file = e.target.files?.[0];
        if (file) {
            setCsvFile(file);
            const reader = new FileReader();
            reader.onload = (event) => {
                try {
                    const text = event.target?.result as string;

                    // Use proper CSV parser instead of naive split
                    const data = parseCSV(text, { debug: true });

                    setCsvData(data);
                    console.log('CSV data loaded:', data.length, 'rows');
                } catch (err) {
                    console.error('Error parsing CSV:', err);
                    setError('Failed to parse CSV file');
                }
            };
            reader.readAsText(file);
        }
    };

    const loadExampleData = async () => {
        try {
            setError(null);
            const response = await fetch('/examples/cassia_analysis_full.csv');
            const text = await response.text();

            // Use proper CSV parser instead of naive split
            const data = parseCSV(text, { debug: true });

            setCsvData(data);
            const mockFile = new File([text], 'cassia_analysis_full.csv', { type: 'text/csv' });
            setCsvFile(mockFile);
            console.log('Example data loaded successfully');
        } catch (error) {
            setError('Failed to load example data.');
        }
    };

    // Load API keys from Supabase account
    const handleLoadApiKeys = async () => {
        setIsLoadingKeys(true);
        setLoadKeyStatus('idle');
        setLoadKeyError('');

        try {
            await loadApiKeys();
            // Get the loaded key for current provider
            const loadedKey = useApiKeyStore.getState().getApiKey(provider);
            if (loadedKey) {
                setApiKey(loadedKey);
                setLoadKeyStatus('success');
                setTimeout(() => setLoadKeyStatus('idle'), 3000);
            } else {
                setLoadKeyError('No API key found for this provider');
                setLoadKeyStatus('error');
                setTimeout(() => setLoadKeyStatus('idle'), 5000);
            }
        } catch (err: any) {
            setLoadKeyError(err.message || 'Failed to load API keys');
            setLoadKeyStatus('error');
            setTimeout(() => setLoadKeyStatus('idle'), 5000);
        } finally {
            setIsLoadingKeys(false);
        }
    };

    // Test API key
    const handleTestApiKey = async () => {
        if (!apiKey.trim()) {
            setTestStatus('error');
            setTestErrorMessage('Please enter an API key first');
            setTimeout(() => setTestStatus('idle'), 3000);
            return;
        }

        setIsTestingApi(true);
        setTestStatus('idle');
        setTestErrorMessage('');

        try {
            const baseUrl = provider === 'custom' ? customBaseUrl : null;
            const customModel = provider === 'custom' ? model : null;
            const { testApiKey } = await import('@/lib/cassia/llm_utils');
            const result = await testApiKey(provider, apiKey, baseUrl, customModel);

            if (result.success) {
                setTestStatus('success');
                setTimeout(() => setTestStatus('idle'), 5000);
            } else {
                setTestStatus('error');
                setTestErrorMessage(result.error || 'API test failed');
                setTimeout(() => setTestStatus('idle'), 5000);
            }
        } catch (err: any) {
            setTestStatus('error');
            setTestErrorMessage(err.message || 'API test failed');
            setTimeout(() => setTestStatus('idle'), 5000);
        } finally {
            setIsTestingApi(false);
        }
    };

    const handleRunScoring = async () => {
        if (!csvData.length || !apiKey) {
            setError('Please upload data and provide API key');
            return;
        }

        const controller = new AbortController();
        abortControllerRef.current = controller;

        setIsLoading(true);
        setError(null);
        setResults(null);
        setProgress({ completed: 0, total: 0, percentage: 0 });

        try {
            // Use customBaseUrl as provider for custom endpoints
            const effectiveProvider = provider === 'custom' ? customBaseUrl : provider;

            const { scoreAnnotationBatch } = await import('@/lib/cassia/scoring');
            const result = await scoreAnnotationBatch({
                csvData,
                apiKey,
                maxWorkers: Number(maxWorkers),
                model,
                provider: effectiveProvider,
                maxRetries: Number(maxRetries),
                reasoningEffort,
                onProgress: (progressData: any) => {
                    setProgress(progressData);
                },
                signal: controller.signal
            } as any);

            if (!result.totalProcessed && !controller.signal.aborted) {
                const reason = result.results.find((row: any) => row.Scoring_Reasoning)?.Scoring_Reasoning;
                throw new Error(reason || 'No annotation could be scored');
            }
            setResults(result);
            console.log('Scoring completed:', result);
        } catch (err: any) {
            if (err.name === 'AbortError' || controller.signal.aborted) {
                setError('Scoring stopped by user');
            } else {
                setError(`Scoring failed: ${err.message}`);
            }
        } finally {
            setIsLoading(false);
            abortControllerRef.current = null;
        }
    };

    const handleStopScoring = () => {
        if (abortControllerRef.current) {
            abortControllerRef.current.abort();
        }
    };

    return (
        <ToolPage title="Scoring Agent" description="Review finished annotations and their reasoning, and give each one a quality score.">
                <div className="grid grid-cols-1 xl:grid-cols-5 gap-8">
                    {/* Left Panel - Configuration */}
                    <div className="xl:col-span-2">
                        <div className="space-y-6">
                            <h2 className="text-xl font-medium mb-6 flex items-center">
                                <span>Configuration</span>
                            </h2>

                            {/* API Key */}
                            <Card>
                                <CardHeader>
                                    <CardTitle className="text-lg flex items-center gap-2">API Key</CardTitle>
                                </CardHeader>
                                <CardContent className="space-y-3">
                                    <Input
                                        type="password"
                                        value={apiKey}
                                        onChange={(e) => setApiKey(e.target.value)}
                                        placeholder="Enter your API key"
                                    />
                                    <Button
                                        onClick={handleLoadApiKeys}
                                        disabled={isLoadingKeys}
                                        variant={loadKeyStatus === 'success' ? 'default' : loadKeyStatus === 'error' ? 'destructive' : 'outline'}
                                        size="sm"
                                        className="w-full"
                                    >
                                        {isLoadingKeys ? (
                                            <>
                                                <Loader2 className="mr-2 h-4 w-4 animate-spin" />
                                                Loading Keys...
                                            </>
                                        ) : loadKeyStatus === 'success' ? (
                                            <>
                                                <CheckCircle className="mr-2 h-4 w-4" />
                                                API Key Loaded
                                            </>
                                        ) : loadKeyStatus === 'error' ? (
                                            <>
                                                <AlertCircle className="mr-2 h-4 w-4" />
                                                Load Failed
                                            </>
                                        ) : (
                                            <>
                                                <Download className="mr-2 h-4 w-4" />
                                                Load from Account
                                            </>
                                        )}
                                    </Button>
                                    {loadKeyStatus === 'error' && loadKeyError && (
                                        <p className="text-xs text-red-700">{loadKeyError}</p>
                                    )}
                                    {loadKeyStatus === 'success' && (
                                        <p className="text-xs text-green-700">API key loaded from your account</p>
                                    )}
                                    <Button
                                        onClick={handleTestApiKey}
                                        disabled={isTestingApi || !apiKey}
                                        variant={testStatus === 'success' ? 'default' : testStatus === 'error' ? 'destructive' : 'outline'}
                                        size="sm"
                                        className="w-full"
                                    >
                                        {isTestingApi ? (
                                            <>
                                                <Loader2 className="mr-2 h-4 w-4 animate-spin" />
                                                Testing API...
                                            </>
                                        ) : testStatus === 'success' ? (
                                            <>
                                                <CheckCircle className="mr-2 h-4 w-4" />
                                                API Key Valid
                                            </>
                                        ) : testStatus === 'error' ? (
                                            <>
                                                <AlertCircle className="mr-2 h-4 w-4" />
                                                Test Failed
                                            </>
                                        ) : (
                                            <>
                                                <Zap className="mr-2 h-4 w-4" />
                                                Test API Key
                                            </>
                                        )}
                                    </Button>
                                    {testStatus === 'error' && testErrorMessage && (
                                        <p className="text-xs text-red-700">{testErrorMessage}</p>
                                    )}
                                    {testStatus === 'success' && (
                                        <p className="text-xs text-green-700">API key is valid and working</p>
                                    )}
                                </CardContent>
                            </Card>

                            {/* Model Selection */}
                            <AgentModelSelector
                                provider={provider}
                                model={model}
                                onProviderChange={setProvider}
                                onModelChange={setModel}
                                customBaseUrl={customBaseUrl}
                                onCustomBaseUrlChange={setCustomBaseUrl}
                                reasoningEffort={reasoningEffort}
                                onReasoningEffortChange={setReasoningEffort}
                            />

                            {/* Analysis Settings */}
                            <Card>
                                <CardHeader>
                                    <CardTitle className="text-lg flex items-center gap-2">Analysis Settings</CardTitle>
                                </CardHeader>
                                <CardContent className="space-y-4">
                                    <div>
                                        <label className="block text-sm font-medium text-foreground mb-2">
                                            Max Workers: {maxWorkers}
                                        </label>
                                        <input
                                            type="range"
                                            min="1"
                                            max="10"
                                            step="1"
                                            value={maxWorkers}
                                            onChange={(e) => setMaxWorkers(Number(e.target.value))}
                                            className="w-full"
                                        />
                                    </div>
                                    <div>
                                        <label className="block text-sm font-medium text-foreground mb-2">
                                            Max Retries: {maxRetries}
                                        </label>
                                        <input
                                            type="range"
                                            min="0"
                                            max="5"
                                            step="1"
                                            value={maxRetries}
                                            onChange={(e) => setMaxRetries(Number(e.target.value))}
                                            className="w-full"
                                        />
                                    </div>
                                </CardContent>
                            </Card>

                            {/* Data Upload */}
                            <Card>
                                <CardHeader>
                                    <CardTitle className="text-lg flex items-center gap-2">Data Upload</CardTitle>
                                </CardHeader>
                                <CardContent className="space-y-4">
                                    <div>
                                        <label className="block text-sm font-medium text-foreground mb-2">Upload CSV File</label>
                                        <input
                                            type="file"
                                            accept=".csv"
                                            onChange={handleFileUpload}
                                            className="w-full px-3 py-2 border border-line rounded-xl text-foreground bg-white"
                                        />
                                    </div>
                                    <Button
                                        onClick={loadExampleData}
                                        variant="outline"
                                        size="sm"
                                        className="w-full"
                                    >
                                        <Upload className="h-4 w-4 mr-2" />
                                        Load Example Data
                                    </Button>
                                    {csvFile && (
                                        <div className="rounded-lg p-3 border border-line">
                                            <p className="text-sm text-foreground">
                                                <strong>File:</strong> {csvFile.name}
                                            </p>
                                            <p className="text-sm text-dim">
                                                Size: {(csvFile.size / 1024).toFixed(1)}KB | Rows: {csvData.length}
                                            </p>
                                        </div>
                                    )}
                                </CardContent>
                            </Card>

                            {/* Run Analysis Button */}
                            <div className="flex gap-3">
                                <Button
                                    onClick={handleRunScoring}
                                    disabled={isLoading || !csvData.length || !apiKey}
                                    className="flex-1"
                                    size="lg"
                                >
                                    {isLoading ? (
                                        <>
                                            <div className="animate-spin rounded-full h-4 w-4 border-b-2 border-white mr-2"></div>
                                            Running Analysis...
                                        </>
                                    ) : (
                                        <>
                                            <Play className="h-4 w-4 mr-2" />
                                            Start Scoring Analysis
                                        </>
                                    )}
                                </Button>
                                {isLoading && (
                                    <Button
                                        onClick={handleStopScoring}
                                        variant="destructive"
                                        size="lg"
                                    >
                                        <Square className="h-4 w-4 mr-2" />
                                        Stop
                                    </Button>
                                )}
                            </div>
                        </div>
                    </div>

                    {/* Right Panel - Results */}
                    <div className="xl:col-span-3">
                        <div className="rounded border border-line p-6">
                            <h2 className="text-xl font-medium mb-6 flex items-center">
                                <span>Results</span>
                            </h2>

                            {isLoading && (
                                <div className="text-center py-12">
                                    <div className="w-16 h-16 bg-ink rounded-full flex items-center justify-center mx-auto mb-4 animate-pulse">
                                        <Target className="h-8 w-8 text-white" />
                                    </div>
                                    <h3 className="text-lg font-medium mb-2">
                                        Running Scoring Analysis
                                    </h3>
                                    <p className="text-dim mb-4">
                                        Evaluating annotation quality...
                                    </p>
                                    {progress.percentage > 0 && (
                                        <div className="rounded-lg p-4 border border-line">
                                            <div className="w-full bg-line rounded-full h-2 mb-2">
                                                <div
                                                    className="bg-ink h-2 rounded-full transition-all duration-300"
                                                    style={{ width: `${progress.percentage}%` }}
                                                ></div>
                                            </div>
                                            <p className="text-sm text-dim">
                                                {progress.completed} / {progress.total} completed ({progress.percentage.toFixed(1)}%)
                                            </p>
                                        </div>
                                    )}
                                </div>
                            )}

                            {error && (
                                <div className="rounded-lg p-4 border border-red-400 bg-red-50">
                                    <h3 className="text-lg font-medium text-red-800 mb-2">Error</h3>
                                    <p className="text-red-700">{error}</p>
                                </div>
                            )}

                            {results && (
                                <div className="space-y-6">
                                    <div className="rounded-lg p-4 border border-green-400 bg-green-50">
                                        <h3 className="text-lg font-medium text-green-800 mb-2">
                                            Analysis Complete!
                                        </h3>
                                        <p className="text-green-700">
                                            Scoring analysis has been completed successfully.
                                        </p>
                                    </div>

                                    {/* Results Display */}
                                    <Card>
                                        <CardHeader>
                                            <CardTitle className="flex items-center gap-2">Scoring Results</CardTitle>
                                        </CardHeader>
                                        <CardContent>
                                            <div className="space-y-4">
                                                <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
                                                    <div className="rounded-lg p-4 border border-line text-center">
                                                        <div className="text-2xl font-bold">
                                                            {results.totalProcessed || 0}
                                                        </div>
                                                        <div className="text-sm text-dim">Total Processed</div>
                                                    </div>
                                                    <div className="rounded-lg p-4 border border-line text-center">
                                                        <div className="text-2xl font-bold">
                                                            {results.averageScore?.toFixed(1) || 'N/A'}
                                                        </div>
                                                        <div className="text-sm text-dim">Average Score</div>
                                                    </div>
                                                    <div className="rounded-lg p-4 border border-line text-center">
                                                        <div className="text-2xl font-bold">
                                                            {results.highQuality || 0}
                                                        </div>
                                                        <div className="text-sm text-dim">High Quality</div>
                                                    </div>
                                                </div>

                                                {results.csvContent && (
                                                    <Button
                                                        onClick={() => {
                                                            const blob = new Blob([results.csvContent], { type: 'text/csv' });
                                                            const url = URL.createObjectURL(blob);
                                                            const a = document.createElement('a');
                                                            a.href = url;
                                                            a.download = 'scoring_results.csv';
                                                            document.body.appendChild(a);
                                                            a.click();
                                                            document.body.removeChild(a);
                                                            URL.revokeObjectURL(url);
                                                        }}
                                                        variant="outline"
                                                        className="w-full"
                                                    >
                                                        <Download className="h-4 w-4 mr-2" />
                                                        Download Results CSV
                                                    </Button>
                                                )}
                                            </div>
                                        </CardContent>
                                    </Card>
                                </div>
                            )}

                            {!isLoading && !results && !error && (
                                <div className="text-center py-12">
                                    <div className="w-16 h-16 rounded-full flex items-center justify-center mx-auto mb-4 border border-line">
                                        <Target className="h-8 w-8 text-dim" />
                                    </div>
                                    <h3 className="text-lg font-medium mb-2">
                                        Ready for Analysis
                                    </h3>
                                    <p className="text-dim">
                                        Upload your annotation data and configure settings to start scoring analysis.
                                    </p>
                                </div>
                            )}
                        </div>
                    </div>
                </div>
        </ToolPage>
    );
}
