import { ToolPage } from '@/components/layout/ToolPage'
import type { Row } from '@/lib/cassia/types';
import { useState, useEffect, useCallback } from 'react';
import { Button } from '@/components/ui/button';
import { Card } from '@/components/ui/card';
import { Input } from '@/components/ui/input';
import { Select, SelectContent, SelectItem, SelectTrigger, SelectValue } from '@/components/ui/select';
import { Textarea } from '@/components/ui/textarea';
import { Label } from '@/components/ui/label';
import { useApiKeyStore, type Provider } from '@/lib/stores/api-key-store';
import type { ReasoningEffort } from '@/lib/config/model-presets';
import { parseCSV } from '@/lib/utils/csv-parser';
import { Upload, CheckCircle, AlertCircle, X, Zap, Loader2, Download, ArrowLeft, Database, FileText, BarChart3 } from 'lucide-react';
import { useDropzone } from 'react-dropzone';
import { AgentModelSelector } from '@/components/AgentModelSelector';
import { CardContent, CardHeader, CardTitle } from '@/components/ui/card';
import { MODELS } from '@/lib/config/model-data';

export default function MergingClient() {
  const [csvData, setCsvData] = useState<Row[] | null>(null);
  const [isProcessing, setIsProcessing] = useState(false);
  const [results, setResults] = useState<Row[] | null>(null);
  const [error, setError] = useState('');
  const [progress, setProgress] = useState('');

  // Form state
  const [detailLevel, setDetailLevel] = useState('broad');
  const [processAllLevels, setProcessAllLevels] = useState(false);
  const [batchSize, setBatchSize] = useState(20);
  const [additionalContext, setAdditionalContext] = useState('');
  const [provider, setProvider] = useState<Provider>('openrouter');
  const [model, setModel] = useState<string>(MODELS.openrouter.fast);
  const [customBaseUrl, setCustomBaseUrl] = useState('');
  const [reasoningEffort, setReasoningEffort] = useState<ReasoningEffort | null>(null);
  const [apiKey, setApiKey] = useState('');
  const [isTestingApi, setIsTestingApi] = useState(false);
  const [testStatus, setTestStatus] = useState<'idle' | 'success' | 'error'>('idle');
  const [testErrorMessage, setTestErrorMessage] = useState<string>('');

  // Load API key from account state
  const [isLoadingKeys, setIsLoadingKeys] = useState(false);
  const [loadKeyStatus, setLoadKeyStatus] = useState<'idle' | 'success' | 'error'>('idle');
  const [loadKeyError, setLoadKeyError] = useState('');

  // Saved provider and keys
  const savedProvider = useApiKeyStore((state) => state.provider);
  const selectedCustomPreset = useApiKeyStore((state) => state.selectedCustomPreset);
  const loadApiKeys = useApiKeyStore((state) => state.loadApiKeys);


  // Start with the saved provider, and always use the key that belongs to the selected one
  useEffect(() => { setProvider(savedProvider); }, [savedProvider]);
  useEffect(() => {
    setApiKey(useApiKeyStore.getState().getApiKey(provider));
  }, [provider, selectedCustomPreset]);

  // Custom file upload for CASSIA results files
  const [uploadedFile, setUploadedFile] = useState<File | null>(null);
  const [isUploading, setIsUploading] = useState(false);

  const onDrop = useCallback(async (acceptedFiles: any[]) => {
    const file = acceptedFiles[0];
    if (!file) return;

    setIsUploading(true);
    setError('');

    try {
      const text = await file.text();
      const parsed = parseCSV(text);

      // Basic validation for CASSIA results format
      if (parsed.length === 0) {
        throw new Error('CSV file is empty');
      }

      const firstRow = parsed[0];
      const requiredColumns = ['True Cell Type', 'Predicted Main Cell Type', 'Predicted Sub Cell Types'];
      const missingColumns = requiredColumns.filter(col => !firstRow.hasOwnProperty(col));

      if (missingColumns.length > 0) {
        throw new Error(`Missing required columns for CASSIA results: ${missingColumns.join(', ')}`);
      }

      setCsvData(parsed);
      setUploadedFile(file);
      setResults(null);
      setProgress(`Loaded ${parsed.length} rows from CASSIA results file`);

    } catch (err: any) {
      setError(`Error parsing CSV file: ${err.message}`);
      setCsvData(null);
      setUploadedFile(null);
    } finally {
      setIsUploading(false);
    }
  }, []);

  const { getRootProps, getInputProps, isDragActive } = useDropzone({
    onDrop,
    accept: {
      'text/csv': ['.csv']
    },
    multiple: false,
    disabled: isUploading || isProcessing
  });

  const clearFile = () => {
    setCsvData(null);
    setUploadedFile(null);
    setResults(null);
    setError('');
    setProgress('');
  };

  // Load example CASSIA results data
  const loadExampleData = async () => {
    setIsUploading(true);
    setError('');

    try {
      const response = await fetch('/examples/cassia_analysis_full.csv');
      if (!response.ok) {
        throw new Error('Failed to fetch example file');
      }
      const text = await response.text();
      const parsed = parseCSV(text);

      if (parsed.length === 0) {
        throw new Error('Example CSV file is empty');
      }

      setCsvData(parsed);
      const mockFile = new File([text], 'cassia_analysis_full.csv', { type: 'text/csv' });
      setUploadedFile(mockFile);
      setResults(null);
      setProgress(`Loaded ${parsed.length} rows from example CASSIA results`);
      console.log('Example data loaded successfully');
    } catch (err: any) {
      setError(`Error loading example data: ${err.message}`);
      setCsvData(null);
      setUploadedFile(null);
    } finally {
      setIsUploading(false);
    }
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

  // Test API key - lazy load llm_utils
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
      const { testApiKey } = await import('@/lib/cassia/llm_utils');
      const baseUrl = provider === 'custom' ? customBaseUrl : null;
      const customModel = provider === 'custom' ? model : null;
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

  // Process - lazy load mergingAnnotation
  const handleProcess = async () => {
    if (!csvData || csvData.length === 0) {
      setError('Please upload a CSV file first');
      return;
    }

    if (!apiKey) {
      setError('Please set your API key first');
      return;
    }

    setIsProcessing(true);
    setError('');
    setResults(null);
    setProgress('Starting annotation merging process...');

    try {
      const { mergeAnnotations, mergeAnnotationsAll } = await import('@/lib/cassia/mergingAnnotation');
      let result;

      // Use customBaseUrl as provider for custom endpoints
      const effectiveProvider = provider === 'custom' ? customBaseUrl : provider;

      if (processAllLevels) {
        setProgress('Processing all detail levels in parallel...');
        result = await mergeAnnotationsAll({
          csvData,
          provider: effectiveProvider,
          model,
          apiKey,
          additionalContext: additionalContext || null,
          batchSize,
          reasoningEffort,
          onProgress: (msg: string) => setProgress(msg)
        });
      } else {
        setProgress(`Processing with ${detailLevel} detail level...`);
        result = await mergeAnnotations({
          csvData,
          provider: effectiveProvider,
          model,
          apiKey,
          additionalContext: additionalContext || null,
          batchSize,
          detailLevel,
          reasoningEffort,
          onProgress: (msg: string) => setProgress(msg)
        });
      }

      setResults(result);
      setProgress('Annotation merging completed successfully!');
    } catch (err: any) {
      setError(`Error during processing: ${err.message}`);
      setProgress('');
    } finally {
      setIsProcessing(false);
    }
  };

  const previewColumns = ['True Cell Type', 'Predicted Main Cell Type', 'Merged_Grouping_1', 'Merged_Grouping_2', 'Merged_Grouping_3']
    .filter(key => results?.[0] && key in results[0]);

  const downloadResults = () => {
    if (!results) return;

    const csvContent = convertToCSV(results);
    const blob = new Blob([csvContent], { type: 'text/csv' });
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = `annotation_merging_results_${new Date().toISOString().split('T')[0]}.csv`;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    URL.revokeObjectURL(url);
  };

  const convertToCSV = (data: any[]) => {
    if (!data || data.length === 0) return '';

    const headers = Object.keys(data[0]);
    const csvRows = [
      headers.join(','),
      ...data.map((row) =>
        headers.map(header => {
          const value = row[header];
          if (value === null || value === undefined) return '';
          return `"${String(value).replace(/"/g, '""')}"`;
        }).join(',')
      )
    ];

    return csvRows.join('\n');
  };

  return (
    <ToolPage title="Annotation Merging" description="Group detailed labels into broader cell types. Upload a CASSIA results file, not raw marker data.">
      <div className="max-w-3xl space-y-6">
        {/* File Upload */}
        <Card className="p-6">
          <h2 className="text-xl font-medium mb-4">Upload CASSIA Results File</h2>

          {!uploadedFile ? (
            <div
              {...getRootProps()}
              className={`border-2 border-dashed rounded-lg p-8 text-center cursor-pointer transition-colors ${
                isDragActive
                  ? 'border-brand bg-pale'
                  : 'border-line hover:border-brand'
              } ${isUploading ? 'opacity-50 cursor-not-allowed' : ''}`}
            >
              <input {...getInputProps()} />
              <div className="space-y-4">
                <div className="mx-auto w-12 h-12 bg-pale rounded-lg flex items-center justify-center">
                  {isUploading ? (
                    <div className="w-6 h-6 border-2 border-brand border-t-transparent rounded-full animate-spin" />
                  ) : (
                    <Upload className="h-6 w-6 text-brand" />
                  )}
                </div>

                <div className="space-y-2">
                  <h3 className="font-medium">
                    {isUploading
                      ? 'Processing file...'
                      : isDragActive
                      ? 'Drop your file here'
                      : 'Upload CASSIA Results File'
                    }
                  </h3>
                  <p className="text-sm text-dim">
                    {isUploading
                      ? 'Please wait while we process your file'
                      : 'Drag & drop a CSV file, or click to browse'
                    }
                  </p>
                </div>

                <div className="text-xs text-dim space-y-1">
                  <div className="flex items-center gap-1"><FileText className="h-3 w-3" /> Supported format: CSV</div>
                  <div className="flex items-center gap-1"><BarChart3 className="h-3 w-3" /> Expected columns: "True Cell Type", "Predicted Main Cell Type", "Predicted Sub Cell Types"</div>
                </div>

                <div className="pt-4 border-t border-line">
                  <Button
                    onClick={(e) => {
                      e.stopPropagation();
                      loadExampleData();
                    }}
                    variant="outline"
                    size="sm"
                    disabled={isUploading}
                    className="group flex items-center gap-2 bg-pale border-line"
                  >
                    <Database className="h-4 w-4 text-brand" />
                    <span className="text-ink">Load Example Data</span>
                  </Button>
                </div>
              </div>
            </div>
          ) : (
            <div className="p-4 bg-green-50 border border-green-200 rounded-lg">
              <div className="flex items-center justify-between">
                <div className="flex items-center space-x-3">
                  <CheckCircle className="h-5 w-5 text-green-700" />
                  <div>
                    <h3 className="font-medium text-green-800">{uploadedFile.name}</h3>
                    <p className="text-sm text-green-700">
                      {csvData?.length ?? 0} rows loaded successfully
                    </p>
                  </div>
                </div>
                <Button
                  variant="ghost"
                  size="sm"
                  onClick={clearFile}
                  className="text-green-700 hover:text-green-700"
                >
                  <X className="h-4 w-4" />
                </Button>
              </div>
            </div>
          )}
        </Card>

        {/* Configuration */}
        <Card className="p-6">
          <h2 className="text-xl font-medium mb-4">Configuration</h2>
          <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
            <div>
              <Label htmlFor="detail-level">Detail Level</Label>
              <Select value={detailLevel} onValueChange={setDetailLevel} disabled={processAllLevels}>
                <SelectTrigger>
                  <SelectValue />
                </SelectTrigger>
                <SelectContent>
                  <SelectItem value="broad">Broad (General categories)</SelectItem>
                  <SelectItem value="detailed">Detailed (Intermediate specificity)</SelectItem>
                  <SelectItem value="very_detailed">Very Detailed (High specificity)</SelectItem>
                </SelectContent>
              </Select>
            </div>

            <div>
              <Label htmlFor="batch-size">Batch Size</Label>
              <Input
                id="batch-size"
                type="number"
                value={batchSize}
                onChange={(e) => setBatchSize(Number(e.target.value) || 20)}
                min="1"
                max="50"
              />
            </div>

          </div>

          {/* Model Configuration */}
          <div className="mt-4">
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
          </div>

          {/* API Key */}
          <Card className="mt-4">
            <CardHeader>
              <CardTitle className="text-lg">API Key</CardTitle>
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

          <div className="mt-4">
            <Label htmlFor="process-all">
              <input
                id="process-all"
                type="checkbox"
                checked={processAllLevels}
                onChange={(e) => setProcessAllLevels(e.target.checked)}
                className="mr-2"
              />
              Process all detail levels in parallel
            </Label>
          </div>

          <div className="mt-4">
            <Label htmlFor="additional-context">Additional Context (Optional)</Label>
            <Textarea
              id="additional-context"
              value={additionalContext}
              onChange={(e) => setAdditionalContext(e.target.value)}
              placeholder="Provide any additional context about the tissue type, species, or experimental conditions that might help with annotation merging..."
              rows={3}
            />
          </div>
        </Card>

        {/* Process Button */}
        <Card className="p-6">
          <Button
            onClick={handleProcess}
            disabled={isProcessing || !csvData || !apiKey}
            className="w-full"
          >
            {isProcessing ? 'Processing...' : 'Start Annotation Merging'}
          </Button>
        </Card>

        {/* Progress */}
        {(progress || isProcessing) && (
          <Card className="p-6">
            <p role="status">{progress || 'Processing...'}</p>
          </Card>
        )}

        {/* Error Display */}
        {error && (
          <Card className="p-6 border-red-200 bg-red-50">
            <div className="text-red-800">
              <h3 className="font-medium mb-2">Error</h3>
              <p>{error}</p>
            </div>
          </Card>
        )}

        {/* Results */}
        {results && (
          <Card className="p-6">
            <div className="flex justify-between items-center mb-4">
              <h3 className="text-lg font-medium">Results</h3>
              <Button onClick={downloadResults}>
                Download CSV
              </Button>
            </div>
            <div className="space-y-2">
              <p>Successfully processed {results.length} clusters</p>
              {processAllLevels && (
                <p className="text-sm text-dim">
                  Results include all three detail levels: Merged_Grouping_1 (broad), Merged_Grouping_2 (detailed), Merged_Grouping_3 (very detailed)
                </p>
              )}
            </div>

            {/* Preview of results */}
            <div className="mt-4 max-h-64 overflow-auto">
              <table className="w-full text-sm">
                <thead className="bg-wash">
                  <tr>
                    {previewColumns.map(key => (
                      <th key={key} className="px-2 py-1 text-left">{key}</th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {results.slice(0, 10).map((row, idx) => (
                    <tr key={idx} className="border-t">
                      {previewColumns.map(key => row[key]).map((value, i) => (
                        <td key={i} className="px-2 py-1 truncate max-w-32">
                          {String(value || '')}
                        </td>
                      ))}
                    </tr>
                  ))}
                </tbody>
              </table>
              {results.length > 10 && (
                <p className="text-sm text-dim mt-2">
                  Showing first 10 of {results.length} results
                </p>
              )}
            </div>
          </Card>
        )}
      </div>
    </ToolPage>
  );
}
