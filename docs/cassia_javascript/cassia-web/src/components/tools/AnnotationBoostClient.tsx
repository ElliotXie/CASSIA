import { ToolPage } from '@/components/layout/ToolPage'
import { useState, useEffect } from 'react';
import { useDropzone } from 'react-dropzone';
// papaparse is imported dynamically to reduce initial bundle size
import { useApiKeyStore, type Provider } from '@/lib/stores/api-key-store';
import { type ReasoningEffort, getDefaultReasoningEffort } from '@/lib/config/model-presets';
import { Button } from '@/components/ui/button';
import { Card, CardContent, CardHeader, CardTitle } from '@/components/ui/card';
import { Input } from '@/components/ui/input';
import { ArrowLeft, Play, HelpCircle, Zap, Upload, Download, FileText, History, BookOpen, Database, AlertCircle, Loader2, CheckCircle, Eye, TrendingUp, Target, Settings, Key, FolderOpen, ScrollText, Search, Microscope } from 'lucide-react';
import { AgentModelSelector } from '@/components/AgentModelSelector';
import { MODELS } from '@/lib/config/model-data';

export default function AnnotationBoostClient() {
    const selectedCustomPreset = useApiKeyStore((state) => state.selectedCustomPreset);
    const savedProvider = useApiKeyStore((state) => state.provider);
    const loadApiKeys = useApiKeyStore((state) => state.loadApiKeys);


    // State management
    const [conversationFile, setConversationFile] = useState<File | null>(null);
    const [conversationData, setConversationData] = useState<string>('');
    const [markerFile, setMarkerFile] = useState<File | null>(null);
    const [markerData, setMarkerData] = useState<any[]>([]);
    const [apiKey, setApiKey] = useState('');
    const [provider, setProvider] = useState<Provider>('openrouter');
    const [model, setModel] = useState<string>(MODELS.openrouter.fast);
    const [customBaseUrl, setCustomBaseUrl] = useState('');
    const [reasoningEffort, setReasoningEffort] = useState<ReasoningEffort | null>(null);
    const [majorClusterInfo, setMajorClusterInfo] = useState('Human PBMC');
    const [numIterations, setNumIterations] = useState(3);
    const [searchStrategy, setSearchStrategy] = useState('breadth');

    const [historySource, setHistorySource] = useState<'csv' | 'manual'>('csv');
    const [manualHistory, setManualHistory] = useState('');
    const [selectedCluster, setSelectedCluster] = useState('');
    const [availableClusters, setAvailableClusters] = useState<string[]>([]);
    const [extractedHistory, setExtractedHistory] = useState('');
    const [availableColumns, setAvailableColumns] = useState<string[]>([]);
    const [selectedClusterColumn, setSelectedClusterColumn] = useState('True Cell Type');
    const [isLoading, setIsLoading] = useState(false);
    const [resultsHtml, setResultsHtml] = useState('');
    const [error, setError] = useState<string | null>(null);
    const [consoleOutput, setConsoleOutput] = useState<string[]>([]);
    const [showInstructions, setShowInstructions] = useState(true);
    const [showFormatInfo, setShowFormatInfo] = useState(false);
    const [isTestingApi, setIsTestingApi] = useState(false);
    const [testStatus, setTestStatus] = useState<'idle' | 'success' | 'error'>('idle');
    const [testErrorMessage, setTestErrorMessage] = useState<string>('');

    // Load API key from account state
    const [isLoadingKeys, setIsLoadingKeys] = useState(false);
    const [loadKeyStatus, setLoadKeyStatus] = useState<'idle' | 'success' | 'error'>('idle');
    const [loadKeyError, setLoadKeyError] = useState('');

    // Console output capture
    useEffect(() => {
        try {
            const originalLog = console.log;
            console.log = function(...args) {
                try {
                    originalLog.apply(console, args);
                    const message = args.map(arg =>
                        typeof arg === 'string' ? arg : JSON.stringify(arg)
                    ).join(' ');
                    if (message.startsWith('Auth store')) return;
                    setConsoleOutput(prev => [...prev.slice(-19), `${new Date().toLocaleTimeString()}: ${message}`]);
                } catch (error) {
                    originalLog('Error in console capture:', error);
                }
            };

            return () => {
                console.log = originalLog;
            };
        } catch (error) {
            console.error('Error setting up console capture:', error);
        }
    }, []);

    // Start with the saved provider. It is only known after hydration, so follow the store.
    useEffect(() => { setProvider(savedProvider); }, [savedProvider]);
    useEffect(() => {
        setReasoningEffort(getDefaultReasoningEffort(provider, model));
        // The model selector updates the effort on later changes
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, []);

    // Always use the key that belongs to the selected provider
    useEffect(() => {
        setApiKey(useApiKeyStore.getState().getApiKey(provider));
    }, [provider, selectedCustomPreset]);

    // File upload handlers
    const onConversationDrop = async (acceptedFiles: File[]) => {
        const file = acceptedFiles[0];
        if (file) {
            setConversationFile(file);
            const Papa = await import('papaparse');
            const reader = new FileReader();
            reader.onload = (e) => {
                const text = e.target?.result as string;
                setConversationData(text);

                // Parse and get available columns
                Papa.parse(text, {
                    header: true,
                    skipEmptyLines: true,
                    complete: (result) => {
                        if (result.data.length > 0) {
                            const columns = Object.keys(result.data[0] as any);
                            setAvailableColumns(columns);
                        }
                    }
                });
            };
            reader.readAsText(file);
        }
    };

    const onMarkerDrop = async (acceptedFiles: File[]) => {
        const file = acceptedFiles[0];
        if (file) {
            setMarkerFile(file);
            const Papa = await import('papaparse');
            Papa.parse(file, {
                header: true,
                skipEmptyLines: true,
                complete: (result) => {
                    setMarkerData(result.data as any[]);
                },
                error: (err) => {
                    setError(`Error parsing marker CSV: ${err.message}`);
                }
            });
        }
    };

    const {
        getRootProps: getConversationRootProps,
        getInputProps: getConversationInputProps,
        isDragActive: isConversationDragActive
    } = useDropzone({
        onDrop: onConversationDrop,
        accept: { 'text/csv': ['.csv'] },
        multiple: false
    });

    const {
        getRootProps: getMarkerRootProps,
        getInputProps: getMarkerInputProps,
        isDragActive: isMarkerDragActive
    } = useDropzone({
        onDrop: onMarkerDrop,
        accept: { 'text/csv': ['.csv'] },
        multiple: false
    });

    // Load available clusters
    const loadClusters = async () => {
        if (!conversationData || !selectedClusterColumn) return;

        try {
            const { getAvailableClusters } = await import('@/lib/cassia/annotationBoost');
            const clusters = await getAvailableClusters(conversationData, selectedClusterColumn);
            setAvailableClusters(clusters);
        } catch (err: any) {
            setError(`Failed to load clusters: ${err.message}`);
        }
    };

    // Extract conversation for selected cluster
    const extractConversation = async () => {
        if (!conversationData || !selectedCluster || !selectedClusterColumn) return;

        try {
            const { extractConversationForCluster } = await import('@/lib/cassia/annotationBoost');
            const extracted = await extractConversationForCluster(conversationData, selectedCluster, selectedClusterColumn);
            setExtractedHistory(extracted);
        } catch (err: any) {
            setError(`Failed to extract conversation: ${err.message}`);
        }
    };

    // Auto-load clusters when conversation data or cluster column changes
    useEffect(() => {
        if (conversationData && selectedClusterColumn) {
            loadClusters();
        }
    }, [conversationData, selectedClusterColumn]);

    // Auto-extract conversation when cluster is selected (no manual button needed)
    useEffect(() => {
        if (conversationData && selectedCluster && selectedClusterColumn) {
            extractConversation();
        }
    }, [selectedCluster, selectedClusterColumn, conversationData]);

    // Load example data by simulating file upload
    const loadExampleData = async () => {
        try {
            setError(null);
            console.log('🔄 Loading example conversation history...');

            // Try to load from public directory (standard Next.js static serving)
            let conversationText, markerText;

            try {
                const conversationResponse = await fetch('/examples/cassia_analysis_full.csv');
                if (conversationResponse.ok) {
                    conversationText = await conversationResponse.text();
                } else {
                    throw new Error('Static file fetch failed');
                }
            } catch {
                console.log('📝 Static file loading failed, using embedded fallback...');
                // Fallback: Use a small sample of the conversation data
                conversationText = `"True Cell Type","Predicted Main Cell Type","Predicted Sub Cell Types","Possible Mixed Cell Types","Marker Number","Marker List","Iterations","Model","Provider","Tissue","Species","Additional Info","Conversation History"
"plasma cell","Plasma Cell","Plasmablast, Circulating Plasma Cell, Short-lived Plasma Cell","","50","IGLL5, IGLV6-57, JCHAIN, FAM92B, IGLC3, IGLC2, IGHV3-7, IGKC, TNFRSF17, IGHG1, AC026369.3, IGHV3-23, IGKV4-1, IGKV1-5, IGHA1, IGLV3-1, IGLV2-11, MYL2, MZB1, IGHG3","1","anthropic/claude-sonnet-5.6","openrouter","large_intestine","human","Example analysis","Example conversation history for plasma cell analysis demonstrating iterative marker analysis workflow."`;
            }

            console.log('🔄 Loading example marker data...');
            try {
                const markerResponse = await fetch('/examples/batch_raw_seurat_example.csv');
                if (markerResponse.ok) {
                    markerText = await markerResponse.text();
                } else {
                    throw new Error('Static file fetch failed');
                }
            } catch {
                console.log('📝 Static marker file loading failed, using embedded fallback...');
                // Fallback: Use a small sample of marker data
                markerText = `"","p_val","avg_log2FC","pct.1","pct.2","p_val_adj","cluster","gene"
"CDH19",0,8.86571097085819,0.996,0.014,0,"monocyte","CDH19"
"NRXN1",0,8.41654303243543,0.974,0.013,0,"monocyte","NRXN1"
"PLP1",0,8.58194567864456,0.917,0.01,0,"monocyte","PLP1"
"LGI4",0,6.89879043296571,0.958,0.059,0,"monocyte","LGI4"
"GPM6B",0,7.23456789012345,0.892,0.023,0,"monocyte","GPM6B"`;
            }

            // Create File objects (simulating real file upload)
            const conversationBlob = new Blob([conversationText], { type: 'text/csv' });
            const markerBlob = new Blob([markerText], { type: 'text/csv' });

            const conversationFile = new File([conversationBlob], 'cassia_analysis_full.csv', { type: 'text/csv' });
            const markerFile = new File([markerBlob], 'batch_raw_seurat_example.csv', { type: 'text/csv' });

            console.log('📁 Simulating file upload...');

            // Simulate the exact file drop process
            onConversationDrop([conversationFile]);
            onMarkerDrop([markerFile]);

            // Set the sample context to match the example data
            setMajorClusterInfo('Human Large Intestine');

            console.log('🎉 Example data loaded successfully!');

        } catch (err: any) {
            setError(`Failed to load example data: ${err.message}`);
            console.error('❌ Error loading example data:', err);
        }
    };

    // Clear console output
    const clearConsole = () => {
        setConsoleOutput([]);
        console.log('🧹 Console cleared');
    };

    // Load API keys from Supabase account
    const handleLoadApiKeys = async () => {
        setIsLoadingKeys(true);
        setLoadKeyStatus('idle');
        setLoadKeyError('');

        try {
            await loadApiKeys();
            // Get the loaded key for current provider (handles custom providers via getApiKey)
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

    // Run iterative analysis
    const handleRunAnalysis = async () => {
        if (!markerData.length || !apiKey) {
            setError('Please upload marker data and provide API key');
            return;
        }

        const historyToUse = historySource === 'csv' ? extractedHistory : manualHistory;
        if (!historyToUse.trim()) {
            setError('Please provide conversation history');
            return;
        }

        setIsLoading(true);
        setError(null);
        setResultsHtml('');
        console.log('🚀 Starting Annotation Boost analysis...');

        try {
            // Use customBaseUrl as provider for custom endpoints
            const effectiveProvider = provider === 'custom' ? customBaseUrl : provider;

            // Filter marker data by selected cluster if a cluster is selected
            let filteredMarkerData = markerData;

            if (selectedCluster && historySource === 'csv') {
                // Find the cluster column in marker data
                const clusterColumnOptions = ['cluster', 'Cluster', 'CLUSTER', 'cell_type', 'Cell_type', 'celltype', 'CellType'];
                let clusterCol = null;
                for (const col of clusterColumnOptions) {
                    if (markerData[0] && col in markerData[0]) {
                        clusterCol = col;
                        break;
                    }
                }

                if (clusterCol) {
                    filteredMarkerData = markerData.filter(row =>
                        row[clusterCol]?.toLowerCase().trim() === selectedCluster.toLowerCase().trim()
                    );
                    console.log(`📊 Filtered marker data: ${filteredMarkerData.length} markers for cluster "${selectedCluster}"`);

                    if (filteredMarkerData.length === 0) {
                        console.warn(`⚠️ No markers found for cluster "${selectedCluster}", using all markers`);
                        filteredMarkerData = markerData;
                    }
                } else {
                    console.log('📊 No cluster column found in marker data, using all markers');
                }
            }

            const { iterativeMarkerAnalysis, extractTopMarkerGenes, generateSummaryReport } = await import('@/lib/cassia/annotationBoost');

            const results = await iterativeMarkerAnalysis(
                majorClusterInfo,
                filteredMarkerData,
                extractTopMarkerGenes(filteredMarkerData, 20), // Extract top genes from filtered data
                historyToUse,
                numIterations,
                effectiveProvider,
                model,
                null, // additionalTask
                0, // temperature
                searchStrategy as 'breadth' | 'depth',
                apiKey,
                reasoningEffort
            );

            // Skip the first message which contains the prompt (matching Python implementation)
            const conversationWithoutPrompt = results.messages.length > 1 ? results.messages.slice(1) : results.messages;

            const htmlReport = await generateSummaryReport(
                conversationWithoutPrompt,
                searchStrategy as 'breadth' | 'depth',
                'per_iteration',
                effectiveProvider,
                model,
                apiKey,
                reasoningEffort
            );
            setResultsHtml(htmlReport);
        } catch (err: any) {
            setError(`Analysis failed: ${err.message}`);
        } finally {
            setIsLoading(false);
        }
    };

    return (
        <ToolPage title="Annotation Boost" description="Re-examine one annotation. The agent tests one hypothesis after another against your marker data." action={!showInstructions && <Button variant="outline" size="sm" onClick={() => setShowInstructions(true)}><BookOpen className="h-4 w-4 mr-2" />Guide</Button>}>
                {/* Instructions Panel - Now under Annotation Boost */}
                {showInstructions && (
                    <div className="rounded-2xl p-6 mb-8 bg-pale">
                        <div className="flex items-start justify-between">
                            <div className="flex items-start space-x-4">
                                <div className="flex-1">
                                    <h3 className="text-lg font-medium mb-3">
                                        Quick Start Guide
                                    </h3>
                                    <div className="text-sm text-foreground">
                                        <div className="grid grid-cols-1 md:grid-cols-3 gap-4">
                                            <div className="flex items-start space-x-2">
                                                <div className="w-6 h-6 bg-white rounded-full flex items-center justify-center flex-shrink-0 mt-0.5">
                                                    <span className="text-ink text-xs font-bold">1</span>
                                                </div>
                                                <div>
                                                    <p className="font-medium">Load Data</p>
                                                    <p className="text-xs text-dim">Upload conversation history CSV + marker genes CSV, or try example data</p>
                                                </div>
                                            </div>
                                            <div className="flex items-start space-x-2">
                                                <div className="w-6 h-6 bg-white rounded-full flex items-center justify-center flex-shrink-0 mt-0.5">
                                                    <span className="text-ink text-xs font-bold">2</span>
                                                </div>
                                                <div>
                                                    <p className="font-medium">Configure</p>
                                                    <p className="text-xs text-dim">Set API key, select cluster, choose analysis parameters</p>
                                                </div>
                                            </div>
                                            <div className="flex items-start space-x-2">
                                                <div className="w-6 h-6 bg-white rounded-full flex items-center justify-center flex-shrink-0 mt-0.5">
                                                    <span className="text-ink text-xs font-bold">3</span>
                                                </div>
                                                <div>
                                                    <p className="font-medium">Analyze</p>
                                                    <p className="text-xs text-dim">Watch real-time progress and download detailed HTML report</p>
                                                </div>
                                            </div>
                                        </div>
                                    </div>
                                </div>
                            </div>
                            <Button
                                variant="ghost"
                                size="sm"
                                onClick={() => setShowInstructions(false)}
                                className="text-dim hover:text-foreground"
                            >
                                ×
                            </Button>
                        </div>
                    </div>
                )}

                <div className="grid grid-cols-1 xl:grid-cols-5 gap-8">
                    {/* Left Panel - Configuration */}
                    <div className="xl:col-span-2">
                        <div className="space-y-6">
                            <h2 className="text-xl font-medium mb-6 flex items-center">
                                <span>Configuration</span>
                            </h2>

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

                            {/* Analysis Settings */}
                            <Card>
                                <CardHeader>
                                    <CardTitle className="text-lg flex items-center gap-2">Analysis Settings</CardTitle>
                                </CardHeader>
                                <CardContent className="space-y-4">
                                    <div>
                                        <label className="block text-sm font-medium text-foreground mb-2">Sample Context</label>
                                        <Input
                                            type="text"
                                            value={majorClusterInfo}
                                            onChange={(e) => setMajorClusterInfo(e.target.value)}
                                            placeholder="e.g., Human PBMC, Mouse Brain"
                                        />
                                    </div>
                                    <div>
                                        <label className="block text-sm font-medium text-foreground mb-2">
                                            Iterations: {numIterations}
                                        </label>
                                        <input
                                            type="range"
                                            min="1"
                                            max="5"
                                            step="1"
                                            value={numIterations}
                                            onChange={(e) => setNumIterations(Number(e.target.value))}
                                            className="w-full"
                                        />
                                    </div>
                                    <div>
                                        <label className="block text-sm font-medium text-foreground mb-2">Search Strategy</label>
                                        <select
                                            value={searchStrategy}
                                            onChange={(e) => setSearchStrategy(e.target.value)}
                                            className="w-full px-3 py-2 border border-line rounded-xl text-foreground bg-white"
                                        >
                                            <option value="breadth">Breadth-First</option>
                                            <option value="depth">Depth-First</option>
                                        </select>
                                    </div>
                                </CardContent>
                            </Card>

                            {/* Data Upload */}
                            <Card>
                                <CardHeader>
                                    <CardTitle className="text-lg flex items-center justify-between">
                                        <span className="flex items-center gap-2">Data Upload</span>
                                        <Button
                                            onClick={loadExampleData}
                                            variant="outline"
                                            size="sm"
                                            className="text-xs "
                                        >
                                            <Database className="h-3 w-3 mr-1" />
                                            Load Example
                                        </Button>
                                    </CardTitle>
                                </CardHeader>
                                <CardContent className="space-y-4">
                                    <div>
                                        <div className="flex items-center justify-between mb-2">
                                            <label className="block text-sm font-medium text-foreground">Conversation History CSV</label>
                                            <Button
                                                variant="ghost"
                                                size="sm"
                                                onClick={() => setShowFormatInfo(!showFormatInfo)}
                                                className="text-xs h-7 px-2 text-muted-foreground hover:text-foreground"
                                            >
                                                <Eye className="h-3 w-3 mr-1" />
                                                {showFormatInfo ? 'Hide Format' : 'View Format'}
                                            </Button>
                                        </div>
                                        {showFormatInfo && (
                                            <div className="mb-3 p-3 rounded-lg border border-line bg-pale text-xs space-y-2">
                                                <p className="font-medium text-foreground">This is the output CSV from a CASSIA Batch run. Required columns:</p>
                                                <div className="overflow-x-auto">
                                                    <table className="w-full border-collapse">
                                                        <thead>
                                                            <tr className="bg-pale">
                                                                <th className="border border-line px-2 py-1 text-left font-semibold">Column</th>
                                                                <th className="border border-line px-2 py-1 text-left font-semibold">Description</th>
                                                            </tr>
                                                        </thead>
                                                        <tbody>
                                                            <tr>
                                                                <td className="border border-line px-2 py-1 font-mono bg-green-50">True Cell Type</td>
                                                                <td className="border border-line px-2 py-1">Cluster identifier (or any cluster column)</td>
                                                            </tr>
                                                            <tr>
                                                                <td className="border border-line px-2 py-1 font-mono bg-green-50">Conversation History</td>
                                                                <td className="border border-line px-2 py-1">Full annotation conversation from CASSIA</td>
                                                            </tr>
                                                        </tbody>
                                                    </table>
                                                </div>
                                                <p className="text-muted-foreground">Other columns (Predicted Main Cell Type, Marker List, etc.) are optional. Use <strong>Load Example</strong> above to see a complete sample.</p>
                                            </div>
                                        )}
                                        <div
                                            {...getConversationRootProps()}
                                            className={` border-2 border-dashed rounded-xl p-6 text-center cursor-pointer transition-all duration-300 ${
                                                isConversationDragActive
                                                    ? 'border-amber-400 bg-amber-50'
                                                    : 'border-line hover:border-amber-300 hover:bg-wash'
                                            }`}
                                        >
                                            <input {...getConversationInputProps()} />
                                            <History className="h-8 w-8 text-dim mx-auto mb-2" />
                                            {conversationFile ? (
                                                <div>
                                                    <p className="text-sm font-medium text-foreground">{conversationFile.name}</p>
                                                    <p className="text-xs text-dim">
                                                        {availableColumns.length} columns detected
                                                    </p>
                                                </div>
                                            ) : (
                                                <div>
                                                    <p className="text-sm text-dim">
                                                        {isConversationDragActive ? "Drop conversation CSV..." : "Upload conversation history"}
                                                    </p>
                                                    <p className="text-xs text-dim mt-1">
                                                        CSV files only
                                                    </p>
                                                </div>
                                            )}
                                        </div>
                                    </div>

                                    <div>
                                        <label className="block text-sm font-medium text-foreground mb-2">Marker Genes CSV</label>
                                        <div
                                            {...getMarkerRootProps()}
                                            className={` border-2 border-dashed rounded-xl p-6 text-center cursor-pointer transition-all duration-300 ${
                                                isMarkerDragActive
                                                    ? 'border-amber-400 bg-amber-50'
                                                    : 'border-line hover:border-amber-300 hover:bg-wash'
                                            }`}
                                        >
                                            <input {...getMarkerInputProps()} />
                                            <FileText className="h-8 w-8 text-dim mx-auto mb-2" />
                                            {markerFile ? (
                                                <div>
                                                    <p className="text-sm font-medium text-foreground">{markerFile.name}</p>
                                                    <p className="text-xs text-dim">
                                                        {markerData.length} rows loaded
                                                    </p>
                                                </div>
                                            ) : (
                                                <div>
                                                    <p className="text-sm text-dim">
                                                        {isMarkerDragActive ? "Drop marker CSV..." : "Upload marker genes"}
                                                    </p>
                                                    <p className="text-xs text-dim mt-1">
                                                        CSV files only
                                                    </p>
                                                </div>
                                            )}
                                        </div>
                                    </div>
                                </CardContent>
                            </Card>

                            {/* History Configuration */}
                            {conversationFile && (
                                <Card>
                                    <CardHeader>
                                        <CardTitle className="text-lg flex items-center gap-2">History Configuration</CardTitle>
                                    </CardHeader>
                                    <CardContent className="space-y-4">
                                        <div className="p-3 rounded-lg border border-amber-200 bg-amber-50 text-xs text-muted-foreground space-y-1">
                                            <p><strong className="text-foreground">Cluster Column</strong> — which column in your CSV identifies each cluster (e.g. "True Cell Type").</p>
                                            <p><strong className="text-foreground">Select Cluster</strong> — pick the cluster you want to boost. The conversation history for that cluster will be extracted automatically.</p>
                                        </div>
                                        <div>
                                            <label className="block text-sm font-medium text-foreground mb-2">History Source</label>
                                            <select
                                                value={historySource}
                                                onChange={(e) => setHistorySource(e.target.value as 'csv' | 'manual')}
                                                className="w-full px-3 py-2 border border-line rounded-xl text-foreground bg-white"
                                            >
                                                <option value="csv">Extract from CSV</option>
                                                <option value="manual">Manual Input</option>
                                            </select>
                                        </div>

                                        {historySource === 'csv' && (
                                            <>
                                                <div>
                                                    <label className="block text-sm font-medium text-foreground mb-2">Cluster Column</label>
                                                    <select
                                                        value={selectedClusterColumn}
                                                        onChange={(e) => setSelectedClusterColumn(e.target.value)}
                                                        className="w-full px-3 py-2 border border-line rounded-xl text-foreground bg-white"
                                                    >
                                                        {availableColumns.map(col => (
                                                            <option key={col} value={col}>{col}</option>
                                                        ))}
                                                    </select>
                                                </div>

                                                {/* Clusters load automatically when conversation file is uploaded */}
                                                {availableClusters.length > 0 && (
                                                    <div>
                                                        <label className="block text-sm font-medium text-foreground mb-2">Select Cluster</label>
                                                        <select
                                                            value={selectedCluster}
                                                            onChange={(e) => setSelectedCluster(e.target.value)}
                                                            className="w-full px-3 py-2 border border-line rounded-xl text-foreground bg-white"
                                                        >
                                                            <option value="">Choose cluster...</option>
                                                            {availableClusters.map(cluster => (
                                                                <option key={cluster} value={cluster}>{cluster}</option>
                                                            ))}
                                                        </select>
                                                    </div>
                                                )}

                                                {/* Conversation is extracted automatically when cluster is selected */}
                                            </>
                                        )}

                                        {historySource === 'manual' && (
                                            <div>
                                                <label className="block text-sm font-medium text-foreground mb-2">Conversation History</label>
                                                <textarea
                                                    value={manualHistory}
                                                    onChange={(e) => setManualHistory(e.target.value)}
                                                    placeholder="Enter conversation history manually..."
                                                    className="w-full px-3 py-2 border border-line rounded-xl text-foreground bg-white min-h-[120px] resize-y"
                                                />
                                            </div>
                                        )}

                                        {extractedHistory && historySource === 'csv' && (
                                            <div className="rounded-lg p-3 border border-green-500 bg-green-50">
                                                <p className="text-sm font-medium text-green-700 mb-2 flex items-center">
                                                    <CheckCircle className="h-4 w-4 mr-2" />
                                                    Conversation Extracted
                                                </p>
                                                <p className="text-xs text-dim max-h-24 overflow-y-auto">
                                                    {extractedHistory.substring(0, 200)}...
                                                </p>
                                            </div>
                                        )}
                                    </CardContent>
                                </Card>
                            )}

                            {/* Run Analysis Button */}
                            <Button
                                onClick={handleRunAnalysis}
                                disabled={isLoading || !markerData.length || !apiKey || !(extractedHistory || manualHistory)}
                                className="w-full"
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
                                        Start Annotation Boost
                                    </>
                                )}
                            </Button>
                        </div>
                    </div>

                    {/* Right Panel - Results & Console */}
                    <div className="xl:col-span-3 space-y-6">
                        {/* Console Output */}
                        <div className="rounded border border-line p-6">
                            <div className="flex items-center justify-between mb-4">
                                <h2 className="text-lg font-medium flex items-center">
                                    <span>Analysis Progress</span>
                                </h2>
                                <Button
                                    onClick={clearConsole}
                                    variant="outline"
                                    size="sm"
                                    className="text-xs"
                                    disabled={consoleOutput.length === 0}
                                >
                                    Clear
                                </Button>
                            </div>
                            <div
                                className="bg-ink rounded-lg p-4 min-h-[200px] max-h-[300px] overflow-y-auto font-mono text-sm"
                                ref={(el) => {
                                    if (el && consoleOutput.length > 0) {
                                        el.scrollTop = el.scrollHeight;
                                    }
                                }}
                            >
                                {consoleOutput.length === 0 ? (
                                    <div className="text-white/80 flex items-center">
                                        <AlertCircle className="h-4 w-4 mr-2" />
                                        Console output will appear here during analysis...
                                    </div>
                                ) : (
                                    <div className="space-y-1">
                                        {consoleOutput.map((line, index) => (
                                            <div key={index} className="text-pale">
                                                {line}
                                            </div>
                                        ))}
                                        {isLoading && (
                                            <div className="flex items-center text-white animate-pulse">
                                                <Loader2 className="h-3 w-3 mr-2 animate-spin" />
                                                Analysis in progress...
                                            </div>
                                        )}
                                    </div>
                                )}
                            </div>
                        </div>

                        {/* Results */}
                        <div className="rounded border border-line p-6">
                            <h2 className="text-xl font-medium mb-6 flex items-center">
                                <span>Boost Results</span>
                            </h2>

                            {isLoading && (
                                <div className="text-center py-12">
                                    <div className="w-16 h-16 bg-ink rounded-full flex items-center justify-center mx-auto mb-4 animate-pulse">
                                        <Zap className="h-8 w-8 text-white" />
                                    </div>
                                    <h3 className="text-lg font-medium mb-2">
                                        Running Annotation Boost
                                    </h3>
                                    <p className="text-dim mb-4">
                                        Performing iterative marker analysis...
                                    </p>
                                    <div className="rounded-lg p-4 border border-line">
                                        <div className="flex justify-center space-x-2">
                                            <div className="w-2 h-2 bg-brand rounded-full animate-bounce"></div>
                                            <div className="w-2 h-2 bg-brand rounded-full animate-bounce" style={{animationDelay: '0.1s'}}></div>
                                            <div className="w-2 h-2 bg-brand rounded-full animate-bounce" style={{animationDelay: '0.2s'}}></div>
                                        </div>
                                        <p className="text-sm text-dim mt-2">
                                            Iteration {Math.min(3, numIterations)} of {numIterations}...
                                        </p>
                                    </div>
                                </div>
                            )}

                            {error && (
                                <div className="rounded-lg p-4 border border-red-400 bg-red-50">
                                    <h3 className="text-lg font-medium text-red-800 mb-2">Error</h3>
                                    <p className="text-red-700">{error}</p>
                                </div>
                            )}

                            {resultsHtml && (
                                <div className="space-y-6">
                                    <div className="rounded-lg p-4 border border-green-400 bg-green-50">
                                        <h3 className="text-lg font-medium text-green-800 mb-2">
                                            Annotation Boost Complete!
                                        </h3>
                                        <p className="text-green-700">
                                            Iterative analysis completed with {numIterations} iterations using {searchStrategy}-first strategy.
                                        </p>
                                    </div>

                                    <Card>
                                        <CardHeader>
                                            <CardTitle className="flex items-center justify-between">
                                                <span className="flex items-center gap-2">Analysis Results</span>
                                                <Button
                                                    onClick={() => {
                                                        const blob = new Blob([resultsHtml], { type: 'text/html' });
                                                        const url = URL.createObjectURL(blob);
                                                        const a = document.createElement('a');
                                                        a.href = url;
                                                        a.download = 'annotation_boost_results.html';
                                                        document.body.appendChild(a);
                                                        a.click();
                                                        document.body.removeChild(a);
                                                        URL.revokeObjectURL(url);
                                                    }}
                                                    variant="outline"
                                                    size="sm"
                                                >
                                                    <Download className="h-4 w-4 mr-2" />
                                                    Download Report
                                                </Button>
                                            </CardTitle>
                                        </CardHeader>
                                        <CardContent>
                                            <iframe
                                                srcDoc={resultsHtml}
                                                className="w-full min-h-[500px] h-[600px] rounded-lg border border-line"
                                                title="Annotation Boost Results"
                                                sandbox="allow-same-origin"
                                            />
                                        </CardContent>
                                    </Card>
                                </div>
                            )}

                            {!isLoading && !resultsHtml && !error && (
                                <div className="text-center py-12">
                                    <div className="w-16 h-16 rounded-full flex items-center justify-center mx-auto mb-4 border border-line">
                                        <Zap className="h-8 w-8 text-dim" />
                                    </div>
                                    <h3 className="text-lg font-medium mb-2">
                                        Ready for Annotation Boost
                                    </h3>
                                    <p className="text-dim">
                                        Upload your conversation history and marker genes to start iterative annotation analysis.
                                    </p>
                                </div>
                            )}
                        </div>
                    </div>
                </div>
        </ToolPage>
    );
}
